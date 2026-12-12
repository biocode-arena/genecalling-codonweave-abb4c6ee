import sys,collections
from pathlib import Path
sys.path.insert(0,'..');import score
src=Path('../dev/mini/i03');genome=score.read_genome(src/'genome.fna');truth=score.read_genes(src/'truth.tsv');new={ct:list(s) for ct,s in genome.items()}
for t in truth:
 if t.kind!='cds':continue
 s=genome[t.contig][t.left-1:t.right];s=s if t.strand=='+' else s[::-1].translate(score.COMPLEMENT)
 c=[s[i:i+3] for i in range(0,len(s),3)]
 c=[('TAG' if x=='TGA' else x) for x in c[:-1]]+[('TGA' if c[-1]=='TAG' else c[-1])]
 s=''.join(c);s=s if t.strand=='+' else s[::-1].translate(score.COMPLEMENT);new[t.contig][t.left-1:t.right]=s
new={k:''.join(v) for k,v in new.items()};rows=[]
for t in truth:
 s=new[t.contig][t.left-1:t.right];s=s if t.strand=='+' else s[::-1].translate(score.COMPLEMENT);kind=t.kind
 if kind=='cds' and (s[-3:] not in ('TAA','TGA') or any(s[i:i+3] in ('TAA','TGA') for i in range(0,len(s)-3,3))):kind='ignore'
 rows.append((t.contig,t.left,t.right,t.strand,kind))
od=Path('derived_dev/code/tag');od.mkdir(parents=True,exist_ok=True)
with (od/'genome.fna').open('w') as f:
 for k,v in new.items():f.write('>'+k+'\n'+v+'\n')
with (od/'truth.tsv').open('w') as f:
 f.write('contig\tleft\tright\tstrand\tkind\n')
 for t in rows:f.write('\t'.join(map(str,t))+'\n')
print(collections.Counter(t[-1] for t in rows))
