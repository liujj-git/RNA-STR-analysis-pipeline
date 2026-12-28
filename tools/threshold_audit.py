#!/usr/bin/env python3
"""File-level review of the two loci with threshold-reaching estimates.

Purpose: reproduce the call-level checks used for the reported loci from already-generated
ExpansionHunter merged VCFs. This is a file audit, not a cohort rerun and not a clinical diagnostic workflow.
"""
import argparse, csv, re
from pathlib import Path

def vcf(path):
    samples=[]; recs=[]
    for line in Path(path).read_text().splitlines():
        if line.startswith('#CHROM'):
            samples=line.split('\t')[9:]
        elif line and not line.startswith('#'):
            p=line.split('\t'); fmt=p[8].split(':')
            info={k:v for k,v in (x.split('=',1) for x in p[7].split(';') if '=' in x)}
            sm={}
            for s,x in zip(samples,p[9:]):
                if x!='.': sm[s]=dict(zip(fmt,x.split(':')))
            recs.append((p,info,sm))
    return samples,recs

def thresholds(path):
    out={}
    rows=Path(path).read_text().splitlines()[1:]
    for x in rows:
        p=x.split('\t'); out[p[0]]=float(p[2])
    return out

def afield(x,i):
    p=x.split('/'); return p[i]

ap=argparse.ArgumentParser()
ap.add_argument('--dna-vcf',required=True)
ap.add_argument('--rna-vcf',required=True)
ap.add_argument('--thresholds',required=True)
ap.add_argument('--out',required=True)
a=ap.parse_args()
th=thresholds(a.thresholds)
dna_samples,dna=vcf(a.dna_vcf); rna_samples,rna=vcf(a.rna_vcf)
rna_loci={info.get('REPID') for _,info,_ in rna}
rows=[]
for locus in ('ATXN8OS','TCF4'):
    p,info,sm=next(x for x in dna if x[1].get('REPID')==locus)
    for s,g in sm.items():
        if g.get('REPCN','.')=='.': continue
        for i,x in enumerate(map(float,g['REPCN'].split('/'))):
            if x>=th[locus]:
                ci=afield(g['REPCI'],i); lo,hi=map(float,ci.split('-'))
                rows.append([s,locus,g['REPCN'],int(x),int(th[locus]),ci,int(lo),int(hi),g['LC'],afield(g['ADFL'],i),afield(g['ADIR'],i),afield(g['ADSP'],i),afield(g['SO'],i),lo<th[locus]<=hi,locus in rna_loci])
with open(a.out,'w',newline='') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['sample','locus','full_REPCN','expanded_REPCN','threshold','expanded_REPCI','CI_lower','CI_upper','LC','expanded_ADFL','expanded_ADIR','expanded_ADSP','expanded_SO','CI_crosses_threshold','RNA_target_record_retained']); w.writerows(rows)
print(f'wrote {len(rows)} target carrier events to {a.out}')
