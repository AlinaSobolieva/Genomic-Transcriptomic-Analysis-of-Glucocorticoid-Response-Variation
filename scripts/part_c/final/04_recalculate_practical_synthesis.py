#!/usr/bin/env python3
# Reproducible postprocessing of exported DESeq2 results from recount3.
# Does not recompute DESeq2, pretend to derive Salmon counts, or infer response eQTL.
from pathlib import Path
import os, hashlib, json, shutil, warnings
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, spearmanr
from sklearn.cluster import KMeans
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE = Path(os.environ.get('DIPLOMA_ROOT') or Path(__file__).resolve().parents[3])
R3 = BASE/'data'/'recount3_exports'
OLD = BASE/'data'/'stage12_reference'
VER = BASE/'data'/'source_verified'
OUT = BASE/'results'
T = OUT/'tables'; F=OUT/'figures'; DOCS=OUT/'audit_generated'
for p in (T,F,DOCS):p.mkdir(parents=True,exist_ok=True)
TIMES=(1,3,5,7,9,11)
SEED=20261106
C = {'ink':'#332C28','terracotta':'#A45C49','sand':'#D5B7A3','muted':'#988B81','slate':'#5E6A75','paper':'#FCFAF8','light':'#EAE3DE','green':'#537669'}
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':C['ink'],'text.color':C['ink'],'savefig.dpi':180, 'font.family':'DejaVu Sans'})

def sha(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()

def put(df,name):
 df.to_csv(T/name,sep='\t',index=False,na_rep='NA',float_format='%.10g')

def savefig(name):
 plt.savefig(F/(name+'.png'),dpi=200,bbox_inches='tight')
 plt.savefig(F/(name+'.svg'),bbox_inches='tight')
 plt.close()

# (1) Existing DESeq2 export, not a new DESeq2 fit.
lrt=pd.read_csv(R3/'RECOUNT3_treatment_time_interaction_LRT.tsv.gz',sep='\t')
assert len(lrt)==25074 and lrt.gene_id.is_unique
id_universe=set(lrt.gene_id)
lrt['gene_base']=lrt.gene_id.str.split('.').str[0]
assert lrt.gene_base.is_unique
lrtsig=set(lrt.loc[lrt.padj<.05,'gene_id'])
assert len(lrtsig)==3157
joined=lrt[['gene_id','gene_base','gene_symbol','baseMean','padj']].rename(columns={'padj':'LRT_FDR'}).copy()
all_priority=set(); per_time=[]; wide=joined.copy(); all_time=[]
for h in TIMES:
 de=pd.read_csv(R3/f'DEX_vs_EtOH_{h:02d}h_gene_DESeq2.tsv.gz',sep='\t')
 assert de.gene_id.is_unique and set(de.gene_id)==id_universe, f'Unmatched genes at {h}'
 de['hour']=h
 de['priority']=(de.padj<.05)&(de.log2FoldChange.abs()>=1)
 de['fdr05']=de.padj<.05
 all_priority.update(de.loc[de.priority,'gene_id'])
 per_time.append({'hour':h,'tested':len(de),'FDR05':int(de.fdr05.sum()),'priority_total':int(de.priority.sum()),'priority_higher':int((de.priority&(de.log2FoldChange>0)).sum()),'priority_lower':int((de.priority&(de.log2FoldChange<0)).sum()),'FDR_missing':int(de.padj.isna().sum())})
 tab=de[['gene_id','log2FoldChange','padj','priority']].rename(columns={'log2FoldChange':f'log2FC_{h}h','padj':f'FDR_{h}h','priority':f'priority_{h}h'})
 wide=wide.merge(tab,on='gene_id',how='left',validate='one_to_one')
 all_time.append(de)

pt=pd.DataFrame(per_time)
old_status = pd.read_csv(OLD/'inputs'/'stage12_DE_six_times.tsv',sep='\t',usecols=['gene_id','time_hours','log2FoldChange','padj_BH_within_time'])
old_status['gene_base']=old_status.gene_id.str.split('.').str[0]
comparisons=[]
for h in TIMES:
 a=old_status.loc[old_status.time_hours==h].copy()
 b=wide[['gene_base',f'log2FC_{h}h',f'FDR_{h}h']]
 both=a.merge(b,on='gene_base',how='inner',validate='one_to_one')
 good=both[['log2FoldChange',f'log2FC_{h}h']].dropna()
 r,p=(spearmanr(good.iloc[:,0],good.iloc[:,1]) if len(good)>2 else (np.nan,np.nan))
 sigold=(both.padj_BH_within_time<.05)&(both.log2FoldChange.abs()>=1)
 signew=(both[f'FDR_{h}h']<.05)&(both[f'log2FC_{h}h'].abs()>=1)
 comparisons.append({'hour':h,'old_new_stable_Ensembl_matched':len(both),'old_priority_on_common':int(sigold.sum()),'new_priority_on_common':int(signew.sum()),'both_priority':int((sigold&signew).sum()),'spearman_log2FC':r,'opposite_sign_when_both_FDR05':int(((np.sign(both.log2FoldChange)!=np.sign(both[f'log2FC_{h}h'])) &(both.padj_BH_within_time<.05)&(both[f'FDR_{h}h']<.05)).sum())})
put(pd.DataFrame(comparisons),'B_old_idxstats_vs_recount3_comparison.tsv')
put(pt,'B_six_time_DE_summary_RECOUNT3.tsv')
wide['priority_any']=wide[[f'priority_{x}h' for x in TIMES]].any(axis=1)
wide['priority_n_times']=wide[[f'priority_{x}h' for x in TIMES]].sum(axis=1)
wide['LRT_sig']=wide.LRT_FDR<.05
assert int(wide.priority_any.sum())==len(all_priority)
put(wide,'B_gene_level_full_25074_times_LRT.tsv.gz')

# (2) Fully specified alternative clustering of DESeq2 log2FCs, not old VST pipeline.
selected=wide.loc[wide.priority_any|wide.LRT_sig].copy()
fc_cols=[f'log2FC_{h}h' for h in TIMES]
fc=selected[fc_cols].to_numpy(dtype=float)
assert np.isfinite(fc).all(),'Nonfinite effect matrix; clustering unsafe'
fc_clip=np.clip(fc,-6,6)
# k-means on signed, unscaled and winsorized fold-change vectors preserves up/down distinction.
km=KMeans(n_clusters=3,n_init=30,random_state=SEED,max_iter=500).fit(fc_clip)
centers=pd.DataFrame(km.cluster_centers_,columns=TIMES)
center_mean=centers.mean(axis=1)
cluster_ids={int(i):'Lower' if i==center_mean.idxmin() else 'StrongHigher' if i==center_mean.idxmax() else 'ModerateHigher' for i in range(3)}
selected['profile_cluster']=[cluster_ids[x] for x in km.labels_]
selected['peak_hour_absFC']=[TIMES[i] for i in np.argmax(np.abs(fc),axis=1)]
selected['FC_direction_at_peak']=[np.sign(v) for v in fc[np.arange(len(fc)),np.argmax(np.abs(fc),axis=1)]]
put(selected,'B_log2FC_temporal_clusters_RECOUNT3.tsv.gz')
clusterstats=[]
for name in ('Lower','ModerateHigher','StrongHigher'):
 w=selected[selected.profile_cluster==name]
 med=np.median(w[fc_cols].to_numpy(),axis=0)
 st={'cluster':name,'n_genes':len(w),'LRT_FDR05':int(w.LRT_sig.sum()),'priority_any':int(w.priority_any.sum())}
 st.update({f'median_log2FC_{h}h':float(v) for h,v in zip(TIMES,med)})
 clusterstats.append(st)
put(pd.DataFrame(clusterstats),'B_temporal_cluster_summary_RECOUNT3.tsv')

# (3) Reconstruct source 1277 rows and map exact symbols + archived stable IDs.
snp=pd.read_csv(OLD/'inputs'/'stage12_candidate_frequencies.tsv',sep='\t')
assert len(snp)==987 and snp.rsID.is_unique
src=pd.read_csv(OLD/'inputs'/'stage12_literature_source_index.tsv',sep='\t',dtype=str)
src=src[src.rsID.isin(snp.rsID)].drop_duplicates().copy()
assert len(src)==1277 and src.rsID.nunique()==987
oldgene=pd.read_csv(OLD/'results'/'stage12_gene_centric_join.tsv',sep='\t',dtype=str)
assert len(oldgene)==742
# Determine mapping for source names using exact, unique current gene symbols.
name_counts=wide.gene_symbol.value_counts(dropna=True)
uniquenames=set(name_counts[name_counts==1].index)
name_to_gid=dict(zip(wide.gene_symbol,wide.gene_id))
source_names=set(src.target_gene.dropna())
old_to_new={b:g for b,g in zip(wide.gene_base,wide.gene_id)}
archived_symbol_to_new={}
for _,r in oldgene.iterrows():
 b=str(r.gene_id).split('.')[0]
 if b in old_to_new:archived_symbol_to_new.setdefault(r.gene_name,old_to_new[b])
source_map={}
for s in source_names:
 if s in uniquenames: source_map[s]=name_to_gid[s]
 elif s in archived_symbol_to_new:source_map[s]=archived_symbol_to_new[s]
# No fuzzy symbol mapping. Record unresolved names independently.
src['new_gene_id']=src.target_gene.map(source_map)
src['mapping_status']=np.where(src.new_gene_id.notna(),'MATCHED_TO_TESTED_RECOUNT3_GENE','NO_UNAMBIGUOUS_MATCH')
newlink=src.loc[src.new_gene_id.notna()].copy()
linked=set(newlink.new_gene_id)
linked_ids={gid:group for gid,group in newlink.groupby('new_gene_id')}
assert linked<=id_universe
# New sample-specific annotations and DE behavior
src=src.merge(wide.drop(columns=['gene_base']),left_on='new_gene_id',right_on='gene_id',how='left',validate='many_to_one')
put(src,'C_1277_published_evidence_rows_with_RECOUNT3.tsv.gz')
linkedsummary=[]
for gid,group in newlink.groupby('new_gene_id'):
 rr=wide.set_index('gene_id').loc[gid]
 row={'gene_id':gid,'gene_symbol':rr.gene_symbol,'n_source_SNP':group.rsID.nunique(),'source_rsIDs':';'.join(sorted(group.rsID.unique())),'source_studies':';'.join(sorted(group.study.dropna().unique())),'LRT_FDR':rr.LRT_FDR,'LRT_FDR05':int(rr.LRT_sig),'priority_any_time':int(rr.priority_any),'priority_n_times':int(rr.priority_n_times)}
 for h in TIMES: row.update({f'log2FC_{h}h':rr[f'log2FC_{h}h'],f'FDR_{h}h':rr[f'FDR_{h}h']})
 linkedsummary.append(row)
linktab=pd.DataFrame(linkedsummary)
put(linktab,'C_literature_linked_genes_RECOUNT3.tsv.gz')
source_names_matched=src.loc[src.mapping_status=='MATCHED_TO_TESTED_RECOUNT3_GENE','target_gene'].nunique()
source_snps_matched=newlink.rsID.nunique()
# 987 SNP summary (joined via wide manually because newlink is only source data; no false multisource sum)
nlinkedmap={rs:set(g.new_gene_id) for rs,g in newlink.groupby('rsID')}
flags=wide.set_index('gene_id')[['priority_any','LRT_sig']]
sp=[]
for row in snp.itertuples(index=False):
  g=nlinkedmap.get(row.rsID,set())
  sp.append({'rsID':row.rsID,'GDU_ALT_AF':row.GDU_ALT_AF,'EUR_ALT_AF':row.EUR_ALT_AF,'abs_delta_AF':row.abs_delta_AF_GDU_EUR,'n_literature_source_genes_tested_recount3':len(g),'any_linked_priority_gene':int(any(bool(flags.at[x,'priority_any']) for x in g)),'any_linked_LRT_gene':int(any(bool(flags.at[x,'LRT_sig']) for x in g)),'linked_genes':';'.join(sorted(wide.set_index('gene_id').loc[list(g),'gene_symbol'])) if g else ''})
put(pd.DataFrame(sp),'C_987_candidate_SNPs_updated_RECOUNT3.tsv')

# (4) Gene-level enrichment, Fisher and expression-decile-conditioned hypergeometric Monte Carlo.
N=len(wide); K=len(linked)
flags_by_time={h:set(wide.loc[wide[f'priority_{h}h'],'gene_id']) for h in TIMES}
outcomes={'Priority_any_time':all_priority,'Time_by_treatment_LRT':lrtsig}
outcomes.update({f'Priority_{h}h':v for h,v in flags_by_time.items()})
rows=[]; permutations=[]
for label,hits in outcomes.items():
 a=len(linked&hits); b=K-a; c=len(hits-linked); d=N-K-c
 assert min(a,b,c,d)>=0
 odds,p_two=fisher_exact([[a,b],[c,d]],alternative='two-sided')
 _,p_up=fisher_exact([[a,b],[c,d]],alternative='greater')
 rows.append({'outcome':label,'universe':N,'literature_linked_genes':K,'all_hit_genes':len(hits),'linked_hit':a,'linked_nonhit':b,'notlinked_hit':c,'notlinked_nonhit':d,'linked_hit_percent':100*a/K,'nonlinked_hit_percent':100*c/(N-K),'odds_ratio':odds,'fisher_two_sided_p':p_two,'fisher_enrichment_upper_p':p_up})
# BH adjustment across two prespecified exploratory outcomes only.
from statsmodels.stats.multitest import multipletests
primary_p=[rows[i]['fisher_two_sided_p'] for i in (0,1)]
primary_q=multipletests(primary_p,method='fdr_bh')[1]
for i,q in zip((0,1),primary_q): rows[i]['fisher_BH_two_outcomes']=float(q)
put(pd.DataFrame(rows),'C_gene_set_overlap_fisher_RECOUNT3.tsv')
# Monte Carlo by decile, hypergeom gives exact marginal random-label distribution for each decile.
order=wide.sort_values(['baseMean','gene_id']).reset_index(drop=True)
order['bin']=np.repeat(np.arange(10),np.diff(np.linspace(0,len(order),11,dtype=int)))
rng=np.random.default_rng(SEED)
for label,hits in list(outcomes.items())[:2]:
 sims=np.zeros(20000,dtype=np.int32)
 expected=0.
 for binno,bgrp in order.groupby('bin'):
  n=len(bgrp); k=int(bgrp.gene_id.isin(linked).sum()); tot=int(bgrp.gene_id.isin(hits).sum())
  expected+=k*tot/n
  if k: sims+=rng.hypergeometric(ngood=tot,nbad=n-tot,nsample=k,size=len(sims))
 obs=len(linked&hits)
 hi=(1+int(np.sum(sims>=obs)))/(1+len(sims))
 lo=(1+int(np.sum(sims<=obs)))/(1+len(sims))
 permutations.append({'outcome':label,'observed_linked_hits':obs,'expected_under_baseMean_decile_matching':expected,'observed_minus_expected':obs-expected,'MC_upper_tail_excess_p':hi,'MC_lower_tail_depletion_p':lo,'MC_two_sided_twice_min_tail':min(1.,2*min(hi,lo)),'reference_2_5_percentile':float(np.percentile(sims,2.5)),'reference_median':float(np.median(sims)),'reference_97_5_percentile':float(np.percentile(sims,97.5)),'draws':len(sims),'seed':SEED,'limits':'Conditional on expression decile only; selection bias, gene length, eQTL ascertainment and cell-type effects remain'})
put(pd.DataFrame(permutations),'C_expression_matched_overlap_20000_simulations_RECOUNT3.tsv')

# (5) Verified primary-source SNP-gene pairs, with new recount3 results (no genomic genotype interaction).
verified=pd.read_csv(VER/'stage12_4_nine_verified_pairs_summary.tsv',sep='\t',dtype=str)
assert len(verified)==9
verified['new_recount3_gene_id']=verified.gene.map(source_map)
v=verified.merge(wide[['gene_id','gene_symbol','LRT_FDR','LRT_sig','priority_any','priority_n_times']+fc_cols+[f'FDR_{x}h' for x in TIMES]],left_on='new_recount3_gene_id',right_on='gene_id',how='left',validate='many_to_one')
v['interpretation']='Published SNP–gene association in another system; A549 is ungenotyped. NOT a newly detected response-eQTL.'
put(v,'C_nine_source_verified_SNP_gene_pairs_updated_RECOUNT3.tsv')

# (6) 11 biomedical genes + six canonical GC response markers.
priority_genes=['CDC6','MCM3','E2F1','CDKN1A','CIDEC','ACSL1','ANGPTL4','IGFBP3','NR1D2','C3','MT2A']
canonical=['FKBP5','TSC22D3','KLF9','DUSP1','PER1','SGK1']
gene_records=[]
for symbol in priority_genes+canonical:
 x=wide.loc[wide.gene_symbol==symbol]
 if len(x)!=1:
  gene_records.append({'gene_symbol':symbol,'mapping_warning':f'{len(x)} matches'})
  continue
 r=x.iloc[0]
 peak_h=max(TIMES,key=lambda t:abs(r[f'log2FC_{t}h']))
 gene_records.append({'gene_symbol':symbol,'gene_id':r.gene_id,'LRT_FDR':r.LRT_FDR,'LRT_sig':int(r.LRT_sig),'any_time_priority':int(r.priority_any),'priority_n_times':int(r.priority_n_times),'peak_hour':peak_h,'peak_log2FC':r[f'log2FC_{peak_h}h'],**{f'log2FC_{t}h':r[f'log2FC_{t}h'] for t in TIMES},**{f'FDR_{t}h':r[f'FDR_{t}h'] for t in TIMES}})
put(pd.DataFrame(gene_records),'B_17_predefined_biomedical_GC_genes.tsv')

# (7) PCA, temporal heatmap, median clusters, 11 gene profile plot, 6h contrast counts, overlap.
pca=pd.read_csv(R3/'RECOUNT3_PCA_coordinates.tsv',sep='\t')
fig,ax=plt.subplots(figsize=(8.2,6.2))
for tr,marker,color in [('DEX','o',C['terracotta']),('EtOH','s',C['slate'])]:
 p=pca[pca.treatment==tr]
 ax.scatter(p.PC1,p.PC2,s=34+3*p.time_hours,c=color,marker=marker,alpha=.8,edgecolor='white',linewidth=.7,label=tr)
 for z in p.itertuples():ax.annotate(f'{z.time_hours}h', (z.PC1,z.PC2),fontsize=6,xytext=(3,3),textcoords='offset points',alpha=.75)
ax.set_title('GSE104714 · recount3 gene-level · sample PCA',fontweight='bold')
ax.set_xlabel('PC1 (80.33% variance)'); ax.set_ylabel('PC2 (5.15% variance)')
ax.legend(frameon=False); fig.tight_layout();savefig('B_recount3_PCA_24samples')

fig,ax=plt.subplots(figsize=(9,4.6))
x=np.arange(len(TIMES));ax.bar(x-.2,pt.priority_lower,width=.4,label='Lower in DEX',color=C['slate'])
ax.bar(x+.2,pt.priority_higher,width=.4,label='Higher in DEX',color=C['terracotta'])
ax.set_xticks(x,[f'{t} h' for t in TIMES]);ax.set_ylabel('Genes |log2FC| ≥ 1, FDR < 0.05')
ax.set_title('DEX vs EtOH · recount3 DESeq2 · six time points',fontweight='bold');ax.legend(frameon=False);fig.tight_layout();savefig('B_recount3_DE_gene_counts_by_time')

cluster_order=['Lower','ModerateHigher','StrongHigher']; profile_color={'Lower':C['slate'],'ModerateHigher':C['muted'],'StrongHigher':C['terracotta']}
fig,ax=plt.subplots(figsize=(9,4.7))
for name in cluster_order:
 w=selected[selected.profile_cluster==name]
 arr=w[fc_cols].to_numpy()
 med=np.median(arr,axis=0)
 ax.plot(TIMES,med,marker='o',lw=2.4,color=profile_color[name],label=f'{name} (n={len(w)})')
 ax.fill_between(TIMES,np.percentile(arr,25,axis=0),np.percentile(arr,75,axis=0),alpha=.10,color=profile_color[name])
ax.axhline(0,ls=':',lw=1,color='gray');ax.set_xticks(TIMES);ax.set_xlabel('Time after treatment (h)');ax.set_ylabel('Median DESeq2 log2FC (DEX/EtOH)')
ax.set_title('Descriptive temporal clusters · signed DESeq2 effects',fontweight='bold');ax.legend(frameon=False);fig.tight_layout();savefig('B_recount3_cluster_median_profiles')

ordered=selected.sort_values('profile_cluster',key=lambda s:pd.Categorical(s,categories=cluster_order,ordered=True)).copy()
# within each cluster order by mean effect to reveal progression
ordered['avgfc']=ordered[fc_cols].mean(axis=1)
ordered=ordered.sort_values(['profile_cluster','avgfc'],key=lambda s:pd.Categorical(s,categories=cluster_order,ordered=True) if s.name=='profile_cluster' else s)
mat=np.clip(ordered[fc_cols].to_numpy(),-3,3)
fig,ax=plt.subplots(figsize=(8,8.7)); im=ax.imshow(mat,aspect='auto',interpolation='nearest',vmin=-3,vmax=3,cmap='RdBu_r')
ax.set_xticks(range(6),[f'{t} h' for t in TIMES]);ax.set_yticks([]);ax.set_ylabel('Selected genes')
ax.set_title('recount3 · temporal DEX / EtOH log2 fold changes',fontweight='bold')
run=0; centers_y=[]; labels_y=[]
for name in cluster_order:
 n=int((ordered.profile_cluster==name).sum())
 if run>0:ax.axhline(run-.5,color='white',lw=2)
 centers_y.append(run+(n-1)/2); labels_y.append(f'{name} ({n})')
 run+=n
ax.set_yticks(centers_y, labels_y);ax.tick_params(axis='y',length=0,labelsize=8)
fig.colorbar(im,ax=ax,shrink=.66,label='log2FC (clipped ±3)');fig.tight_layout();savefig('B_recount3_temporal_log2FC_heatmap')

profiles=pd.read_csv(R3/'RECOUNT3_priority_gene_VST_group_means.tsv',sep='\t')
fig,axs=plt.subplots(4,3,figsize=(11,10),sharex=True)
for ax,s in zip(axs.ravel(),priority_genes):
 p=profiles[profiles.gene_symbol==s]
 for tr,color in [('DEX',C['terracotta']),('EtOH',C['slate'])]:
  pr=p[p.treatment==tr].sort_values('time_hours')
  if len(pr):ax.plot(pr.time_hours,pr.VST_expression,marker='o',ms=3,color=color,label=tr)
 ax.set_title(s,fontsize=10,fontweight='bold');ax.set_xticks(TIMES)
for ax in axs.ravel()[len(priority_genes):]:ax.axis('off')
handles=[Line2D([0],[0],color=C['terracotta'],marker='o',label='DEX'),Line2D([0],[0],color=C['slate'],marker='o',label='EtOH')]
fig.legend(handles=handles,loc='lower center',ncol=2,frameon=False)
fig.suptitle('Eleven predefined biomedical genes · recount3 VST (group means)',fontweight='bold',fontsize=13)
fig.supxlabel('Time (h)');fig.supylabel('VST expression');fig.tight_layout(rect=[0,.045,1,.96]);savefig('B_recount3_11_biomedical_gene_timecourses')

fig,ax=plt.subplots(figsize=(7.8,4.8))
plotset=pd.DataFrame(rows).iloc[:2]
x=np.arange(2);wd=.31
ax.bar(x-wd/2,plotset.linked_hit_percent,width=wd,color=C['terracotta'],label=f'Literature-linked (n={K})')
ax.bar(x+wd/2,plotset.nonlinked_hit_percent,width=wd,color=C['slate'],label=f'Other tested (n={N-K})')
ax.set_xticks(x,['Time-specific priority','Treatment × time LRT']);ax.set_ylabel('Proportion of genes (%)');ax.set_title('Literature-linked targets vs other expressed genes',fontweight='bold');ax.legend(frameon=False);fig.tight_layout();savefig('C_recount3_literature_gene_overlap')

# (8) JSON audit, counts of overlaps with old analysis, checksums, data scope.
old_linked=set(oldgene.gene_id.str.split('.').str[0])
now_linked={x.split('.')[0] for x in linked}
new_lrt_bases={x.split('.')[0] for x in lrtsig}
old_lrt=pd.read_csv(OLD/'inputs'/'stage12_interaction_LRT.tsv',sep='\t')
old_lrt_bases={x.split('.')[0] for x in old_lrt.loc[old_lrt.padj_BH<.05,'gene_id']}
priority_bases={x.split('.')[0] for x in all_priority}
old_de=old_status.copy()
old_de['flag']=((old_de.padj_BH_within_time<.05)&(old_de.log2FoldChange.abs()>=1))
old_pr_bases=set(old_de.loc[old_de.flag,'gene_base'])
manifest={'status':'RECOUNT3_BC_POSTPROCESSING_COMPLETED_GO_REACTOME_NEED_CURATED_SETS','timestamp':'2026-11-06',
          'source':{'GEO':'GSE104714','SRA':'SRP119557','libraries':24,'expression_source':'recount3 scaled gene-body coverage AUC, counts approximations; not independent fragment counts',
                   'DE_results':'From user-run R DESeq2; not refit by Python'},
          'parameters':{'count_filter':'count>=10 in >=2 libraries','priority':'padj <0.05 AND |log2FC|>=1 at any time','LRT':'time:treatment interaction; padj<0.05','clustering':'k=3 k-means on signed six DESeq2 log2FC; clipping at ±6; seed 20261106; candidate union of LRT or any-time priority; NOT original VST cluster method', 'permutation':'20,000 independent hypergeometric draws by 10 baseMean deciles; seed 20261106'},
          'B':{'genes_before':63856,'tested':N,'LRT_FDR05':len(lrtsig),'any_time_priority':len(all_priority),'cluster_membership':{x:int((selected.profile_cluster==x).sum()) for x in cluster_order},'old_new_LRT_gene_overlap_stable_Ensembl':len(new_lrt_bases&old_lrt_bases),'old_new_priority_overlap_stable_Ensembl':len(priority_bases&old_pr_bases)},
          'C':{'frozen_SNP':987,'literature_evidence_unique_rows':len(src),'published_target_names':len(source_names),'mapped_unique_target_names':int(source_names_matched),'new_linked_gene_count':K,'SNP_with_mapped_literature_gene':int(source_snps_matched),'mapped_linked_priority_genes':len(linked&all_priority),'mapped_linked_LRT_genes':len(linked&lrtsig),'SNP_with_priority_linked_gene':int(sum(any(bool(flags.at[x,'priority_any']) for x in nlinkedmap.get(rs,set())) for rs in snp.rsID)),'SNP_with_LRT_linked_gene':int(sum(any(bool(flags.at[x,'LRT_sig']) for x in nlinkedmap.get(rs,set())) for rs in snp.rsID)),'source_verified_pairs':len(verified),'unambiguous_gene_mapping':'Exact current gene symbol or old archived Ensembl stable ID only; unambiguous matches; no fuzzy matching','old_source_linked_gene_count':len(oldgene)},
          'experimental_limits':['No individual donor genotype information for A549; cannot detect GC response-eQTL','Cross-cell-line evidence inventory not causal verification','recount3 uses coverage-derived scaled count approximations; confirmatory FASTQ quantification remains optional stronger evidence','Time point replicates n=2 per treatment/time','GO/Reactome recalculation requires organism-specific curated annotation libraries and R execution; original idxstats GO does not validate new clusters','Temporal clustering is separately specified and not identical to old VST-based clusters','Overlap permutation adjusts expression deciles only, not gene length/ascertainment/cell-type context'],
          'input_sha256':{p.name:sha(p) for p in [R3/'RECOUNT3_treatment_time_interaction_LRT.tsv.gz',R3/'GEO_to_recount3_verified_crosswalk.tsv',OLD/'inputs'/'stage12_literature_source_index.tsv',OLD/'inputs'/'stage12_candidate_frequencies.tsv',VER/'stage12_4_nine_verified_pairs_summary.tsv']}}
(DOCS/'FINAL_ANALYSIS_AUDIT.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
print(json.dumps({'B':manifest['B'],'C':manifest['C'],'overlap':permutations},ensure_ascii=False,indent=2))
