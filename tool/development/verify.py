#!/usr/bin/env python3
"""Coordinate, stop-set, packaging and thread-count checks on supplied data."""
import sys,json,subprocess,os
from pathlib import Path
sys.path.insert(0,'..');import score
root=Path('results/verification');root.mkdir(parents=True,exist_ok=True)
items=sorted(Path('../dev/mini').iterdir());seen=0
for d in items:
 genome=score.read_genome(d/'genome.fna');out=root/(d.name+'.gff3')
 p=subprocess.run(['./genecaller/run.sh',str(d/'genome.fna'),str(out),'1'],capture_output=True,text=True,check=True)
 pred=score.read_predictions(out,{k:len(v) for k,v in genome.items()})
 target=score.read_predictions(Path('results/final')/d.name/'out.gff3',{k:len(v) for k,v in genome.items()})
 assert sorted((g.contig,g.left,g.right,g.strand) for g in pred.valid)==sorted((g.contig,g.left,g.right,g.strand) for g in target.valid)
 assert not pred.n_invalid
 keys=[g.key for g in pred.valid];assert len(keys)==len(set(keys));seen+=len(keys)
 for line in out.read_text().splitlines():
  if line.startswith('#'):continue
  r=line.split('\t');s=genome[r[0]][int(r[3])-1:int(r[4])]
  if r[6]=='-':s=s[::-1].translate(score.COMPLEMENT)
  attrs=dict(x.split('=',1) for x in r[8].split(';'))
  stops=[{'TAA','TAG','TGA'},{'TAA','TAG'},{'TAA','TGA'}][int(attrs['stop_set'])]
  assert attrs['partial'][1]=='1' or s[-3:] in stops
  assert all(s[i:i+3] not in stops for i in range(0,len(s)-3,3))
meta=json.loads(Path('genecaller/tool.json').read_text());assert meta['execution_profiles']==[{'device':'cpu','sequence_type':'dna'}]
print('Validated',seen,'rows; no invalid coordinates, duplicate stops or internal stops; 1-thread and 8-thread coordinates agree.')
# The test fixture is derived entirely from supplied i04 sequence.
s=''.join(score.read_genome(Path('../dev/mini/i04/genome.fna')).values())
with (root/'ambiguous.fna').open('w') as f:
 f.write('>ambiguous first-word identifier\n'+'N'*7+s[:1200]+'N'*101+s[1301:3500].lower()+'N'*4+'\n')
 f.write('>tiny\nAT\n>short\n'+s[10000:10301]+'\n')
