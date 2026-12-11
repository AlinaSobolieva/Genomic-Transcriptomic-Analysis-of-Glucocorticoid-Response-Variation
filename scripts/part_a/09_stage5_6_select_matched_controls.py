#!/usr/bin/env python3
"""DIPLOMA / Part A / Stage 5.6: reproducible, PRELIMINARY LD-component-safe matching.

Inputs already produced by stages 4, 5.4 and 5.5B. No new downloads and no
third-party Python libraries. Uses only candidate and control EUR MAF, annotation,
GDU/EUR genotype callability and measured EUR LD components. NEVER uses GDU-EUR
allele-frequency difference to select controls.

IMPORTANT: a local-LD component graph computed from a heterogeneously sampled
candidate/control set does NOT establish comparable genome-wide LD density or
exclude >1Mb LD. This is a provisional matched pool, not the final null model.
"""
from __future__ import annotations
import collections
import csv
import json
import math
import sys
from pathlib import Path
from statistics import mean, median

HERE = Path(__file__).resolve().parent
SRC = HERE / 'STAGE5_MATCHED_BACKGROUND_RESULTS'
OUT = SRC / 'STAGE5_6_MATCHING_RESULTS'
OUT.mkdir(parents=True, exist_ok=True)
N_CONTROLS_PER_CANDIDATE = 8
EUR_MAF_CALIPER = 0.005


def get_path(filename, dirs):
    for d in dirs:
        p = d / filename
        if p.is_file(): return p
    raise FileNotFoundError(f'Could not find {filename} under: {dirs}')


def read_tsv(path):
    with open(path, 'r', encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(path, rows, headers):
    with open(path, 'w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=headers, delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(rows)


def chrom_key(chrom, pos, ref, alt):
    return f'{chrom}:{int(pos)}:{ref}:{alt}'


def num(x): return float(x)


def svg_bars(path, title, names, values, x_label, upper=None):
    W, H = 960, 455
    left,right,top,bottom = 90,30,70,100
    plot_w, plot_h = W-left-right, H-top-bottom
    vmax = upper if upper else max(values)*1.12 if values else 1
    bar_w = plot_w/len(names)
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
           '<rect width="100%" height="100%" fill="white"/>',
           f'<text x="{left}" y="34" font-family="Arial" font-size="22" font-weight="bold">{title}</text>',
           f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top+plot_h}" stroke="#444"/>',
           f'<line x1="{left}" y1="{top+plot_h}" x2="{left+plot_w}" y2="{top+plot_h}" stroke="#444"/>']
    for i, (label, value) in enumerate(zip(names, values)):
        x = left+i*bar_w+bar_w*.14; h=plot_h*value/vmax; y=top+plot_h-h
        out.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{bar_w*.72:.1f}" height="{h:.1f}" fill="#3b82a0"/>')
        out.append(f'<text x="{left+(i+.5)*bar_w:.1f}" y="{y-7:.1f}" text-anchor="middle" font-family="Arial" font-size="12">{value}</text>')
        out.append(f'<text x="{left+(i+.5)*bar_w:.1f}" y="{top+plot_h+20}" text-anchor="middle" font-family="Arial" font-size="11">{label}</text>')
    out.append(f'<text x="{left+plot_w/2}" y="{H-17}" font-family="Arial" font-size="13" text-anchor="middle">{x_label}</text>')
    out.append('</svg>')
    path.write_text('\n'.join(out), encoding='utf-8')


def main():
    candidates = read_tsv(get_path('step5_candidate_matching_targets.tsv', [SRC, HERE]))
    options = read_tsv(get_path('step5_4_control_options_after_1Mb.tsv', [SRC, HERE]))
    ld_sites = read_tsv(get_path('step5_5B_EUR_LD_sites.tsv', [SRC, HERE]))
    ld_pairs = read_tsv(get_path('step5_5B_EUR_high_LD_pairs.tsv', [SRC, HERE]))
    gdu_pool = read_tsv(get_path('step5_GDU_background_pool_preEUR.tsv', [SRC, HERE]))
    eur_sites = read_tsv(get_path('step5_EUR_background_sites_preQC.tsv', [SRC, HERE]))
    frequencies = read_tsv(get_path('allele_frequencies_QC_pass.tsv', [HERE/'STAGE4_FREQUENCIES_RESULTS', HERE]))
    candidate_meta={r['rsID']:r for r in candidates}
    targets={k:v for k,v in candidate_meta.items() if v['LD_representative']=='YES'}
    if len(candidate_meta)!=1011 or len(targets)!=987:
        raise AssertionError(f'Unexpected target panel: {len(candidate_meta)} total, {len(targets)} LD reps')

    controls_ld = {r['SITE_KEY']:r for r in ld_sites if r['TYPE']=='CONTROL'}
    ld_candidate_sites = {r['SITE_KEY'] for r in ld_sites if r['TYPE']=='CANDIDATE'}
    if len(controls_ld)!=30248 or len(ld_candidate_sites)!=1011:
        raise AssertionError('Wrong Stage5.5B LD matrix size')
    candidate_ld_key={r['rsID']:r['SITE_KEY'] for r in ld_sites if r['TYPE']=='CANDIDATE'}
    cand_freq={r['rsID']:r for r in frequencies}
    pool_by_key={chrom_key(r['CHROM'],r['POS_GRCh38'],r['REF'],r['ALT']):r for r in gdu_pool}
    eur_by_key={}
    for r in eur_sites:
        parts=r['ALLELES'].split(',')
        if len(parts)!=2 or any(len(x)!=1 or x not in 'ACGT' for x in parts):continue
        k=chrom_key(r['CHROM'].replace('chr',''),r['POS'],parts[0],parts[1])
        if k in eur_by_key:
            raise AssertionError(f'Duplicate EUR key {k}')
        eur_by_key[k]=r

    # Measured local LD pairs (within one megabase only)
    disallowed_candidate_control = set()
    for p in ld_pairs:
        if p['SITE1_TYPE']!=p['SITE2_TYPE']:
            disallowed_candidate_control.add(p['SITE1_KEY'])
            disallowed_candidate_control.add(p['SITE2_KEY'])

    # Best record per candidate x independent control LD component
    grouped=collections.defaultdict(dict)
    contexts={r['rsID']:r['GDU_ANN_context'] for r in candidates}
    for r in options:
        rid=r['candidate_rsID']
        if rid not in targets: continue  # 24 correlated candidate loci reserved for sensitivity
        key=chrom_key(r['control_CHROM'],r['control_POS_GRCh38'],r['control_REF'],r['control_ALT'])
        if key not in controls_ld or key not in pool_by_key or key not in eur_by_key:
            raise AssertionError(f'Missing exact control in upstream tables: {key}')
        if key in disallowed_candidate_control: continue
        if float(r['abs_EUR_MAF_difference'])>EUR_MAF_CALIPER + 1e-10:
            raise AssertionError('EUR MAF mismatch larger than predefined caliper')
        if int(r['distance_to_nearest_mapped_candidate_bp']) <= 1000000:
            raise AssertionError('Nearby candidate site in distance-screened data')
        if r['control_GDU_ANN_context']!=contexts[rid]:
            raise AssertionError('Mismatched annotation context')
        if int(r['control_EUR_N_CALLED'])<478 or int(r['control_GDU_N_CALLED_after_DP_GQ'])<93:
            raise AssertionError('Background call rate below threshold')
        comp=int(controls_ld[key]['EUR_LOCAL_LD_COMPONENT_ID'])
        cand_n=int(cand_freq[rid]['GDU_n_called_postQC'])
        score=(round(float(r['abs_EUR_MAF_difference']), 12),
               abs(int(r['control_GDU_N_CALLED_after_DP_GQ'])-cand_n),
               -int(r['control_GDU_N_CALLED_after_DP_GQ']), key)
        existing=grouped[rid].get(comp)
        if existing is None or score<existing[0]: grouped[rid][comp]=(score,r,key)

    choices={rid:sorted(groups,key=lambda comp:(groups[comp][0],comp)) for rid, groups in grouped.items()}
    if set(choices)!=set(targets):raise AssertionError('Not all primary candidates have options')
    # Deterministic augmenting-path bipartite allocation of candidate slots to unique LD components.
    # The sort order prioritizes scarce candidate contexts, then MAF closeness and callability.
    assignments_by_component={}
    assignments_by_slot={}
    all_slots=[(rid,slot) for rid in sorted(choices,key=lambda rid:(len(choices[rid]),rid))
               for slot in range(1,N_CONTROLS_PER_CANDIDATE+1)]
    sys.setrecursionlimit(15000)
    def assign(slot, visited):
        rid=slot[0]
        for comp in choices[rid]:
            if comp in visited:continue
            visited.add(comp)
            prev=assignments_by_component.get(comp)
            if prev is None or (prev!=slot and assign(prev,visited)):
                assignments_by_component[comp]=slot
                assignments_by_slot[slot]=comp
                return True
        return False
    failed=[slot for slot in all_slots if not assign(slot,set())]
    if failed:
        raise AssertionError(f'Not enough globally independent controls: {failed[:8]}')
    if len(assignments_by_slot)!=len(targets)*N_CONTROLS_PER_CANDIDATE:
        raise AssertionError('Slot allocation incomplete')

    # Build one row per candidate/control option. Never use GDU-EUR AF delta in matching.
    rows=[]
    for (rid,slot),comp in sorted(assignments_by_slot.items()):
        _,opt,key=grouped[rid][comp]
        target=targets[rid]
        cand=cand_freq[rid]
        ctrl=pool_by_key[key]; eur=eur_by_key[key]; ld=controls_ld[key]
        control_af=float(eur['EUR_ALT_AF'])
        control_an=int(eur['EUR_AN'])
        control_ac=int(eur['EUR_ALT_AC'])
        if control_an <=0 or not math.isclose(control_ac/control_an,control_af,rel_tol=1e-6,abs_tol=1e-8):
            raise AssertionError('Invalid EUR control allele frequency')
        control_gdu_an=int(ctrl['GDU_AN_DP10_GQ20'])
        control_gdu_ac=int(ctrl['GDU_ALT_AC_DP10_GQ20'])
        if control_gdu_an<=0 or not (0<=control_gdu_ac<=control_gdu_an):
            raise AssertionError('Invalid GDU control allele counts')
        rows.append({
            'candidate_rsID':rid,
            'candidate_SITE_KEY':candidate_ld_key[rid],
            'candidate_EUR_MAF':f"{float(target['EUR_MAF_preliminary']):.9f}",
            'candidate_EUR_ALT_AF':f"{float(cand['EUR_ALT_AF']):.9f}",
            'candidate_GDU_n_called_DP10_GQ20':cand['GDU_n_called_postQC'],
            'candidate_GDU_ANN_context':target['GDU_ANN_context'],
            'control_option':slot,
            'control_SITE_KEY':key,
            'control_LD_component_id':comp,
            'control_EUR_high_LD_neighbors_in_selected_31259_sites':ld['EUR_HIGH_LD_NEIGHBOR_COUNT'],
            'control_CHROM':opt['control_CHROM'],
            'control_POS_GRCh38':opt['control_POS_GRCh38'],
            'control_REF':opt['control_REF'], 'control_ALT':opt['control_ALT'],
            'control_GDU_ANN_context':opt['control_GDU_ANN_context'],
            'control_EUR_MAF':f"{float(opt['control_EUR_MAF']):.9f}",
            'control_EUR_ALT_AF':f"{control_af:.9f}",
            'control_EUR_ALT_AC':control_ac, 'control_EUR_AN':control_an,
            'control_EUR_n_called':eur['EUR_N_CALLED'],
            'control_GDU_ALT_AC_after_DP_GQ':control_gdu_ac,
            'control_GDU_AN_after_DP_GQ':control_gdu_an,
            'control_GDU_ALT_AF_after_DP_GQ':f"{control_gdu_ac/control_gdu_an:.9f}",
            'control_GDU_n_called_after_DP_GQ':ctrl['GDU_n_called_DP10_GQ20'],
            'abs_EUR_MAF_difference':f"{float(opt['abs_EUR_MAF_difference']):.9f}",
            'distance_to_nearest_candidate_bp':opt['distance_to_nearest_mapped_candidate_bp'],
            'matching_status':'PROVISIONAL_LD_COMPONENT_SAFE_NOT_LD_DENSITY_MATCHED',
        })

    primary_path=OUT/'matched_background_provisional.tsv'
    write_tsv(primary_path,rows,list(rows[0]))

    candidate_count=collections.Counter(r['candidate_rsID'] for r in rows)
    chosen_ctrl_keys=[r['control_SITE_KEY'] for r in rows]
    chosen_comps=[r['control_LD_component_id'] for r in rows]
    if len(set(chosen_ctrl_keys))!=len(rows) or len(set(chosen_comps))!=len(rows):
        raise AssertionError('Repeated control locus or repeated LD cluster')
    if set(candidate_count)!=set(targets) or set(candidate_count.values())!={8}:
        raise AssertionError('Missing controls for primary candidates')

    # Verify no high-LD pair between two selected controls or selected controls and candidates.
    chosen=set(chosen_ctrl_keys)
    high_pairs_selected=[]
    for p in ld_pairs:
        a,b=p['SITE1_KEY'],p['SITE2_KEY']
        if a in chosen and (b in chosen or b in ld_candidate_sites): high_pairs_selected.append(p)
        if b in chosen and (a in chosen or a in ld_candidate_sites): high_pairs_selected.append(p)
    if high_pairs_selected:raise AssertionError(f'Selected high-LD pairs: {high_pairs_selected[:3]}')

    # Chromosomal balance is a DIAGNOSTIC ONLY: it was not a matching constraint.
    candidate_chr=collections.Counter(str(targets[r]['CHROM']) for r in targets)
    control_chr=collections.Counter(str(r['control_CHROM']) for r in rows)
    chr_balance=[]
    for chrom in range(1,23):
        chrom=str(chrom)
        c_pct=100*candidate_chr[chrom]/len(targets)
        b_pct=100*control_chr[chrom]/len(rows)
        chr_balance.append({'CHROM':chrom,'candidate_count':candidate_chr[chrom],
                            'candidate_percent':f'{c_pct:.4f}',
                            'control_count':control_chr[chrom],
                            'control_percent':f'{b_pct:.4f}',
                            'control_minus_candidate_percentage_points':f'{b_pct-c_pct:.4f}'})
    write_tsv(OUT/'step5_6_chromosome_balance.tsv',chr_balance,list(chr_balance[0]))
    max_chr_abs_diff_pp=max(abs(float(x['control_minus_candidate_percentage_points'])) for x in chr_balance)
    pair_err=[float(r['abs_EUR_MAF_difference']) for r in rows]
    cand_calls=[int(cand_freq[r]['GDU_n_called_postQC']) for r in sorted(targets)]
    ctrl_calls=[int(r['control_GDU_n_called_after_DP_GQ']) for r in rows]
    context_count=collections.Counter(targets[r]['GDU_ANN_context'] for r in targets)
    matched_context=collections.Counter(r['control_GDU_ANN_context'] for r in rows)
    summary={
      'stage':'5.6_PRELIMINARY_MATCHING_NOT_FINAL_LD_DENSITY_BALANCE',
      'primary_LD_representative_candidates':len(targets),
      'other_QC_PASS_candidates_reserved_for_sensitivity':len(candidate_meta)-len(targets),
      'controls_per_primary_candidate':N_CONTROLS_PER_CANDIDATE,
      'matched_candidate_control_rows':len(rows),
      'unique_control_sites':len(chosen),
      'unique_control_EUR_local_high_LD_components':len(set(chosen_comps)),
      'high_LD_pairs_among_selected_controls_or_against_candidates_within_1Mb':len(high_pairs_selected),
      'MAF_difference_max':max(pair_err),
      'chromosome_max_abs_percentage_point_difference':max_chr_abs_diff_pp,
      'chromosome_matching_performed':False,
      'MAF_difference_mean':mean(pair_err),
      'MAF_difference_median':median(pair_err),
      'candidate_mean_EUR_MAF':mean(float(targets[r]['EUR_MAF_preliminary']) for r in targets),
      'selected_control_mean_EUR_MAF':mean(float(r['control_EUR_MAF']) for r in rows),
      'GDU_called_candidate_mean':mean(cand_calls),
      'GDU_called_control_mean':mean(ctrl_calls),
      'candidate_context_counts':dict(context_count),
      'selected_control_context_counts':dict(matched_context),
      'EUR_site_FILTER_QUAL':'not available in this GDS (cannot infer PASS)',
      'matching_uses_delta_AF_GDU_EUR':False,
      'limitations':[ 'Local r2 graph contains heterogeneously sampled candidate and control sites: LD neighborhood density is NOT comparable between categories',
                      'Local r2 threshold and <=1Mb distance do not exclude long-range LD',
                      'Chromosome distribution is not matched; inspect step5_6_chromosome_balance.tsv and refine genomic-context balance before final test',
                      'Full cross-platform comparable callability remains unverified; EUR DP/GQ and site QUAL/FILTER absent',
                      'Stage5 final background, density matching/technical comparability and diagnostics signoff still pending']
    }
    (OUT/'step5_6_matching_summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    balance=[
      {'metric':'primary_candidates','candidate_value':len(targets),'control_value':len(rows),'rule':'8 control choices per primary candidate'},
      {'metric':'mean_EUR_MAF','candidate_value':f"{summary['candidate_mean_EUR_MAF']:.9f}",'control_value':f"{summary['selected_control_mean_EUR_MAF']:.9f}",'rule':'|MAF difference| <= 0.005 per pair'},
      {'metric':'mean_GDU_valid_GT_count','candidate_value':f"{mean(cand_calls):.4f}",'control_value':f"{mean(ctrl_calls):.4f}",'rule':'both >=95% GT call rate; individual DP/GQ available for GDU only'},
      {'metric':'mean_abs_EUR_MAF_pair_diff','candidate_value':'','control_value':f"{mean(pair_err):.9f}",'rule':'monitor, never match by delta GDU-EUR'},
      {'metric':'max_abs_EUR_MAF_pair_diff','candidate_value':'','control_value':f"{max(pair_err):.9f}",'rule':'<=0.005'},
      {'metric':'control_high_LD_pair_count','candidate_value':'','control_value':len(high_pairs_selected),'rule':'0 by matched panel local r2>=0.8 within 1Mb'},
    ]
    for key in sorted(context_count):
        balance.append({'metric':f'context_{key}', 'candidate_value':context_count[key],
                        'control_value':matched_context[key], 'rule':'exactly 8 controls per context-matched candidate'})
    balance.append({'metric':'max_chromosome_abs_difference_percentage_points','candidate_value':'','control_value':f'{max_chr_abs_diff_pp:.4f}','rule':'diagnostic; chromosome was NOT matched'})
    write_tsv(OUT/'step5_6_balance_summary.tsv',balance,list(balance[0]))
    cover=[{'rsID':rid,'n_controls':candidate_count[rid], 'context':targets[rid]['GDU_ANN_context'],
            'max_abs_EUR_MAF_difference':max(float(z['abs_EUR_MAF_difference']) for z in rows if z['candidate_rsID']==rid)}
           for rid in sorted(targets)]
    write_tsv(OUT/'step5_6_candidate_coverage.tsv',cover,list(cover[0]))

    breaks=[0,.0005,.001,.0015,.002,.0025,.003,.0035,.004,.0045,.00501]
    names=[f'{breaks[i]:.4f}-{min(breaks[i+1],.005):.4f}' for i in range(len(breaks)-1)]
    counts=[sum(breaks[i]<=v<breaks[i+1] for v in pair_err) for i in range(len(breaks)-1)]
    svg_bars(OUT/'diagnostic_MAF_pair_difference.svg', 'EUR minor allele frequency matching', names, counts, 'Absolute EUR MAF difference (candidate vs control)')
    cats=sorted(context_count)
    svg_bars(OUT/'diagnostic_genomic_context.svg','Genomic context balance: controls / 8',cats,[matched_context[x]//8 for x in cats],'Annotation category (candidate counts equal scaled control counts)')
    svg_bars(OUT/'diagnostic_GDU_valid_genotypes.svg','GDU: called genotypes after DP/GQ filter',['cand 93','cand 94','cand 95','cand 96','cand 97','ctrl 93','ctrl 94','ctrl 95','ctrl 96','ctrl 97'],
             [cand_calls.count(x) for x in range(93,98)]+[ctrl_calls.count(x) for x in range(93,98)],'Called diploid GDU samples (n = 97)')
    (OUT/'README_STAGE5_6_UA.md').write_text(
        "# Частина A, етап 5.6 — ПРОМІЖНИЙ matching\n\n"
        "Це відтворюваний результат добору для **987 попередньо незалежних за локальним LD кандидатів**, "
        "а не остаточно завершений етап 5. 24 решта QC-PASS кандидатів зберігаються для аналізу чутливості.\n\n"
        "- По 8 контролів на кожного з 987 кандидатів, без повторення контрольних варіантів або їхніх локальних LD-компонентів.\n"
        "- EUR MAF |різниця| <= 0,005, геномний контекст категоріально ідентичний, GDU та EUR call rate >=95%.\n"
        "- Усі контролі знаходяться далі 1 Mb від будь-якого з 1112 картованих літературних кандидатів.\n"
        "- Відмінність частот GDU–EUR НЕ використовувалася при підборі.\n"
        "- Перевірка LD обмежена r² >= 0,8 і відстанню <=1 Mb; LD density категорій не можна порівнювати за неоднаково відібраними сайтами.\n"
        "- Хромосомний розподіл не був змінною matching: подивіться step5_6_chromosome_balance.tsv; невідповідність потребує додаткової перевірки.\n"
        "- DP/GQ та FILTER/QUAL EUR недоступні у цьому GDS; міжплатформна callability не доведена.\n\n"
        "**Не запускати етап 6, доки не перевірено LD density / стабільність matching та технічні обмеження.**\n",
        encoding='utf-8')
    print('=== STAGE 5.6 PRELIMINARY MATCHING COMPLETE ===')
    for x in ('primary_LD_representative_candidates','controls_per_primary_candidate','matched_candidate_control_rows','unique_control_sites','unique_control_EUR_local_high_LD_components','high_LD_pairs_among_selected_controls_or_against_candidates_within_1Mb','MAF_difference_max'):
       print(x,summary[x])
    print('Saved outputs:',OUT)
    print('IMPORTANT: STAGE 5 NOT YET FINAL — independent LD density and technical callability limitations.')

if __name__=='__main__': main()
