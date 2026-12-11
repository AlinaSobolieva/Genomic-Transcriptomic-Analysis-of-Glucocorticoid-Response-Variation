#!/usr/bin/env python3
"""Verify nine published SNP–gene pairs without spreadsheet dependencies.
Reads source XLSX files via OOXML (zipfile + XML streaming). Never reinterprets
Moore's expression log2FC as genotype effect or Nguyen's STARR Yes as A549 validation.
"""
import argparse
import csv
import hashlib
import io
import json
import os
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
from collections import Counter

NS='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
RID='{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id'


def sha256(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for buf in iter(lambda:f.read(1024*1024),b''):h.update(buf)
 return h.hexdigest()


def a1_col(address):
 """e.g. AA72 -> 27 (1 based)."""
 p=re.match(r'([A-Z]+)', address)
 if not p: raise ValueError('No A1 cell address '+address)
 num=0
 for c in p.group(1):num=num*26+ord(c)-64
 return num


def sheets_from_xlsx(xlsx_bytes):
 result={}
 with zipfile.ZipFile(io.BytesIO(xlsx_bytes)) as z:
  shared=[]
  if 'xl/sharedStrings.xml' in z.namelist():
   with z.open('xl/sharedStrings.xml') as s:
    for _, node in ET.iterparse(s,events=('end',)):
     if node.tag==NS+'si':
      shared.append(''.join(t.text or '' for t in node.iter(NS+'t')))
      node.clear()
  book=ET.fromstring(z.read('xl/workbook.xml'))
  rels=ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
  paths={x.attrib['Id']:x.attrib['Target'] for x in rels}
  for sh in book.find(NS+'sheets'):
   name=sh.attrib['name']; path=paths[sh.attrib[RID]]
   if path.startswith('/'):path=path[1:]
   elif not path.startswith('xl/'):path='xl/'+path.lstrip('/')
   data=[]
   with z.open(path) as inp:
    for _, row in ET.iterparse(inp,events=('end',)):
     if row.tag!=NS+'row':continue
     cells={}
     for cell in row.findall(NS+'c'):
      v=cell.find(NS+'v')
      val=v.text if v is not None else ''
      typ=cell.attrib.get('t','')
      if typ=='s' and val:val=shared[int(val)]
      if typ=='inlineStr':val=''.join(t.text or '' for t in cell.iter(NS+'t'))
      cells[a1_col(cell.attrib['r'])]=val
     if cells:
      n=max(cells)
      data.append((int(row.attrib.get('r','0')), [cells.get(k,'') for k in range(1,n+1)]))
     row.clear()
   result[name]=data
 return result


def row_with_fields(raw, header_row=1):
 hdr=next(x for n,x in raw if n==header_row)
 ans=[]
 for n,vals in raw:
  if n<=header_row:continue
  ans.append((n,{str(k):vals[i] if i<len(vals) else '' for i,k in enumerate(hdr) if k}))
 return ans


def grab(rows, gene, snp):
 hits=[]
 for number, item in rows:
  g=item.get('Gene_symbol','') or item.get('PGx-eQTL gene','')
  variant=item.get('SNP','') or item.get('Genotyped SNPs','')
  if str(g).strip()==gene and str(variant).strip()==snp:hits.append((number,item))
 if len(hits)!=1:raise ValueError(f'Expected one exact source row for {gene} {snp}, found {len(hits)}')
 return hits[0]


def as_float(v):
 return float(str(v)) if str(v).strip() else None


def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('--nguyen-zip',required=True,help='Original Nguyen gkac1045 supplemental ZIP')
 ap.add_argument('--moore-xlsx',required=True,help='Original Moore 41398_2021_1756_MOESM1_ESM XLSX')
 ap.add_argument('--old-audit',default=str(Path(__file__).resolve().parents[1]/'inputs'/'stage12_4_previous_11_records.tsv'))
 ap.add_argument('--out',default=str(Path(__file__).resolve().parents[1]/'results'))
 args=ap.parse_args()
 out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
 with zipfile.ZipFile(args.nguyen_zip) as z:
  names=[n for n in z.namelist() if n.lower().endswith('.xlsx') and 'supplementary_data_2_' in n.lower()]
  if len(names)!=1:raise ValueError(f'Expected Nguyen Supplementary Data 2 once, found {names}')
  ngbytes=z.read(names[0])
 ngs=sheets_from_xlsx(ngbytes)
 mrs=sheets_from_xlsx(Path(args.moore_xlsx).read_bytes())
 ngraw=ngs['Sheet1']
 nghead=next(x for n,x in ngraw if n==2)
 ngrows=[]
 for n, vals in ngraw:
  if n<=2:continue
  ngrows.append((n,{str(k):vals[i] if i<len(vals) else '' for i,k in enumerate(nghead) if k}))
 mcombined=row_with_fields(mrs['6_all_GR_eQTLs'])
 mfemale=row_with_fields(mrs['7_female_GR_eQTLs'])
 m_sex=row_with_fields(mrs['10_snpxsex_results'])
 sex_hit=[(num, r) for num, r in m_sex if r.get('SNP')=='rs113406520' and r.get('Probe_ID')=='ILMN_1779147']
 if len(sex_hit)!=1: raise ValueError('Expected one independent sex interaction result for ENC1 rs113406520')
 sex_row, sex_data=sex_hit[0]
 with open(args.old_audit,encoding='utf-8-sig',newline='') as fp:
  prev=list(csv.DictReader(fp,delimiter='\t'))
 if len(prev)!=11 or len({(x['gene'],x['rsID']) for x in prev})!=9:
  raise ValueError('Prior audit count mismatch: expected 11 records / 9 SNP-gene pairs')
 
 written=[]; found_unique={}; statuses=Counter()
 for rec in prev:
  x=dict(rec)
  g=x['gene'];s=x['rsID'];stratum=x['source_stratum']
  x.update({'original_file':'','original_sheet':'','original_row':'',
            'original_probe_id':'','original_FDR':'','original_DE_log2FC_NOT_ALLELE_EFFECT':'',
            'original_source_A1':'','original_source_A2':'',
            'GR_ChIP_FDR001_reproducible':'','GR_ChIP_FDR005_reproducible':'',
            'GR_dependent_STARR_locus_activity':'',
            'A549_STARR_cortisol':'','A549_STARR_C297':'',
            'LCL_STARR_cortisol':'','LCL_STARR_C297':'',
            'Moore_SNPxSex_source_row':'','Moore_SNPxSex_raw_p':'',
            'Moore_SNPxSex_adjusted_p':'',
            'cell_context':'','independent_supplement_status':'',
            'interpretation_guardrail':''})
  if x['firsthand_SNP_gene_evidence_status']=='ORIGINAL_SUPPLEMENT_ROW_VERIFIED':
   x['independent_supplement_status']='PREVIOUSLY_VERIFIED_ARLOTH_OR_MARANVILLE'
   x['cell_context']=x['original_system']
   x['interpretation_guardrail']='Source SNP-gene pair verified in prior stage; original file not among the two new uploads.'
  elif g=='ZNF367':
   num,r=grab(ngrows,g,s)
   x.update({'original_file':names[0], 'original_sheet':'Sheet1', 'original_row':str(num),
             'GR_ChIP_FDR001_reproducible':r['Reproducible at FDR 0.01'],
             'GR_ChIP_FDR005_reproducible':r['Reproducible at FDR 0.05'],
             'GR_dependent_STARR_locus_activity':r['Does locus harbor GR-dependent STARR-seq activity?'],
             'A549_STARR_cortisol':r['Cortisol_A549'],
             'A549_STARR_C297':r['C297_A549'],
             'LCL_STARR_cortisol':r['Cortisol_LCL'],
             'LCL_STARR_C297':r['C297_LCL'],
             'original_source_A1':r['REF'], 'original_source_A2':r['ALT'],
             'cell_context':'PGx-eQTL discovery: 30 LCLs; STARR-seq follow-up in A549 and LCL',
             'independent_supplement_status':'NEW_ORIGINAL_SUPPLEMENT_ROW_VERIFIED',
             'interpretation_guardrail':'No numerical PGx-eQTL FDR in this row. STARR-locus activity Yes does not mean this SNP validates in A549: A549 cortisol and C297 are Non-Sig.'})
   if r['Cortisol_A549'].strip().lower() not in ('non-sig','non-sig.','non-sig ') or r['C297_A549'].strip().lower() not in ('non-sig','non-sig.','non-sig '):
    raise ValueError('Unexpected Nguyen A549 result; re-evaluate interpretation')
  elif g in ('SLC7A7','ENC1','PDK4'):
   source=mfemale if stratum=='Female-specific' else mcombined
   n,r=grab(source,g,s)
   origfdr=as_float(r['fdr'])
   match=re.search(r'FDR\s*=\s*([0-9.Ee+\-]+)',x['source_index_statistical_note'])
   if not match or abs(float(match.group(1))-origfdr)>1e-7:
    raise ValueError(f'Frozen literature FDR differs from original supplement: {g} {s} {stratum}, original={origfdr}')
   x.update({'original_file':os.path.basename(args.moore_xlsx),
             'original_sheet':'7_female_GR_eQTLs' if stratum=='Female-specific' else '6_all_GR_eQTLs',
             'original_row':str(n),'original_probe_id':r['Probe_Id'],
             'original_FDR':str(r['fdr']),
             'original_DE_log2FC_NOT_ALLELE_EFFECT':str(r.get('log2FC.females',r.get('log2FC',''))),
             'original_source_A1':str(r.get('A1',r.get('M1',''))),
             'original_source_A2':str(r.get('A2',r.get('A2',''))),
             'cell_context':'Peripheral blood; baseline vs dexamethasone; sex-stratified subset' if stratum=='Female-specific' else 'Peripheral blood; baseline vs dexamethasone; combined sample',
             'independent_supplement_status':'NEW_ORIGINAL_SUPPLEMENT_ROW_VERIFIED',
             'interpretation_guardrail':'Source FDR is for GR-eQTL; source log2FC column is transcript response, NOT SNP allele effect. Sex-stratum hit is not SNP-by-sex interaction.'})
   if g=='ENC1' and s=='rs113406520':
    x['Moore_SNPxSex_source_row']=str(sex_row)
    x['Moore_SNPxSex_raw_p']=str(sex_data['Pr(>|t|)'])
    x['Moore_SNPxSex_adjusted_p']=str(sex_data['AdjP'])
    if not (float(sex_data['AdjP'])>0.05 and float(sex_data['Pr(>|t|)'])>0.05):
     raise ValueError('SNP x sex interaction needs new interpretation')
  else:raise ValueError('Unexpected pending source '+g+' '+s)
  statuses[x['independent_supplement_status']]+=1
  if x['independent_supplement_status']=='NEW_ORIGINAL_SUPPLEMENT_ROW_VERIFIED':
   found_unique[(g,s)]=(x['original_sheet'],x['original_row'])
  written.append(x)
 
 if len(found_unique)!=7 or statuses['NEW_ORIGINAL_SUPPLEMENT_ROW_VERIFIED']!=9 or statuses['PREVIOUSLY_VERIFIED_ARLOTH_OR_MARANVILLE']!=2:
  raise ValueError(f'Unexpected verification counts: {found_unique}, {statuses}')
 for x in written:
  if not (x['original_FDR']=='' or 0<float(x['original_FDR'])<.05):raise ValueError('Invalid nominal source FDR')
 head=list(written[0].keys())
 p=out/'stage12_4_all_11_evidence_rows_reverified.tsv'
 with open(p,'w',encoding='utf-8',newline='') as fp:
  wr=csv.DictWriter(fp,fieldnames=head,delimiter='\t');wr.writeheader();wr.writerows(written)
 summary={
  'status':'PASS_NEW_SUPPLEMENT_INDEPENDENT_VERIFICATION',
  'independently_new_verified_pairs':7,
  'pairs_verified_in_prior_stage':2,
  'total_verified_unique_SNP_gene_pairs':9,
  'total_source_evidence_rows':11,
  'new_individual_evidence_rows':9,
  'original_workbooks':{'Nguyen_gkac1045_zip_sha256':sha256(args.nguyen_zip),
                        'Nguyen_Supplementary_Data_2_nested_file_sha256':hashlib.sha256(ngbytes).hexdigest(),
                        'Moore_s41398_zipless_xlsx_sha256':sha256(args.moore_xlsx)},
  'previous_audit_sha256':sha256(args.old_audit),
  'evidence_status_counts':dict(statuses),
  'exceptions':['Nguyen ZNF367: STARR-seq Yes (locus-level) but both A549 allelic comparisons Non-Sig.',
    'Moore GR-eQTL FDR is not an allele-effect sign or magnitude. Moore log2FC columns are transcript response, not genetic effect.',
    'Moore ENC1 rs113406520: explicit SNPxsex test row 771, p=0.30150598, adjusted p=0.99836038 (not significant).',
    'LCL cortisol/A549 STARR experiments differ from GSE104714 dexamethasone RNA-seq.',
    'GRCh38 variant coordinates in part A were not compared with original positions via liftover here.',
    'Previous SGK1 and SLC7A7 evidence remains dependent on earlier source review, not the two new uploads.',
    'Exploratory A549 DESeq2 FDR remain unvalidated due to idxstats-derived gene counts.']}
 pjson=out/'stage12_4_final_verification_manifest.json'
 pjson.write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
 print('STAGE12.4 ORIGINAL SOURCE INDEPENDENT VERIFICATION PASS | prior 2 | newly 7 | all 9 pairs | 11 rows')
 print('Nguyen ZNF367: A549 STARR cortisol Non-Sig; C297 Non-Sig (no A549 validation)')
 print('Outputs:',out)
 return summary

if __name__=='__main__':main()
