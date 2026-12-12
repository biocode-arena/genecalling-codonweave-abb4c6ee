import sys,random,collections
from pathlib import Path
sys.path.insert(0,'..');import score
rng=random.Random(67167)
genome=score.read_genome(Path('../dev/mini/i01/genome.fna'));ts=score.read_genes(Path('../dev/mini/i01/truth.tsv'));stops={'TAA','TAG','TGA'}
for rate in [.45,.58]:
 od=Path('derived_dev/gc')/str(rate);od.mkdir(parents=True,exist_ok=True);new={};rows=[]
 def mutate(s):return ''.join(('G' if x=='A' else 'C') if x in 'AT' and rng.random()<rate else x for x in s)
 for ct,s in genome.items():
  v=list(mutate(s))
  for t in ts:
   if t.contig!=ct or t.kind!='cds':continue
   seq=s[t.left-1:t.right];seq=seq if t.strand=='+' else seq[::-1].translate(score.COMPLEMENT)
   m=seq[:3]
   for i in range(3,len(seq)-3,3):
    c=mutate(seq[i:i+3]);m+=('C'+c[1:]) if c in stops else c
   m+=seq[-3:]
   if t.strand=='-':m=m[::-1].translate(score.COMPLEMENT)
   v[t.left-1:t.right]=m
  new[ct]=''.join(v)
 for t in ts:
  s=new[t.contig][t.left-1:t.right];s=s if t.strand=='+' else s[::-1].translate(score.COMPLEMENT)
  kind=t.kind
  if s[-3:] not in stops or any(s[i:i+3] in stops for i in range(0,len(s)-3,3)):kind='ignore'
  rows.append((t.contig,t.left,t.right,t.strand,kind))
 with (od/'genome.fna').open('w') as f:
  for ct,s in new.items():f.write('>'+ct+'\n'+s+'\n')
 with (od/'truth.tsv').open('w') as f:
  f.write('contig\tleft\tright\tstrand\tkind\n')
  for t in rows:f.write('\t'.join(map(str,t))+'\n')
 b=''.join(new.values());print(rate,(b.count('G')+b.count('C'))/len(b),collections.Counter(t[-1] for t in rows))
