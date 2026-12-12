#!/usr/bin/env python3
"""Fit numeric initialization statistics from the authorized mini development data.
Not used by build.sh or run.sh. No genome sequence is saved in the output.
"""
import argparse
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser()
p.add_argument('dev',type=Path);p.add_argument('out',type=Path);p.add_argument('--exclude',default='')
a=p.parse_args(); enc={'A':0,'C':1,'G':2,'T':3}
pos=np.zeros(64);neg=np.zeros(64)
for d in sorted(a.dev.iterdir()):
 if not (d/'genome.fna').exists() or d.name==a.exclude:continue
 seq={};name=''
 for line in (d/'genome.fna').read_text().splitlines():
  if line.startswith('>'):name=line[1:].split()[0];seq[name]=''
  else:seq[name]+=line.upper().strip()
 c=np.zeros(64);b=np.zeros(64)
 for line in (d/'truth.tsv').read_text().splitlines()[1:]:
  ct,l,r,strand,kind=line.split('\t')
  if kind!='cds':continue
  s=seq[ct][int(l)-1:int(r)]
  if strand=='-':s=s[::-1].translate(str.maketrans('ACGT','TGCA'))
  v=[enc.get(x,4) for x in s];wt=min(1,900/len(s))
  for i in range(3,len(v)-5):
   if max(v[i:i+3])>3:continue
   x=v[i]*16+v[i+1]*4+v[i+2]
   rc=(3-v[i+2])*16+(3-v[i+1])*4+3-v[i]
   if i%3==0:c[x]+=wt
   else:b[x]+=.2*wt
   b[rc]+=.2*wt
 # Equal item contribution after removal of genomic base-composition bias.
 bp=(b+2)/(b.sum()+128)
 cp=(c+2)/(c.sum()+128)
 odds=cp/bp
 for x in [48,50,56]:odds[x]=1
 odds=np.clip(odds,.05,8)
 pos+=np.log(odds)
 neg+=1
values=pos/neg
with a.out.open('w') as f:
 f.write('# Codon enrichment prior, fitted on supplied mini development CDS only.\n')
 f.write(' '.join(f'{x:.8f}' for x in values)+'\n')
