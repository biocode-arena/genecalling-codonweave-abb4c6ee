import sys,random,collections,subprocess,dataclasses
from pathlib import Path
sys.path.insert(0,'..');import score
src=Path('../dev/mini/i03');genome=score.read_genome(src/'genome.fna');truth=score.read_genes(src/'truth.tsv')
for keep in [.25,.5,.75]:
 rng=random.Random(7731);new={ct:list(s) for ct,s in genome.items()};nkeep=nchange=0
 for t in truth:
  if t.kind!='cds':continue
  s=genome[t.contig][t.left-1:t.right];s=s if t.strand=='+' else s[::-1].translate(score.COMPLEMENT);c=[s[i:i+3] for i in range(0,len(s),3)]
  for i in range(len(c)-1):
   if c[i]=='TGA':
    if rng.random()>keep:c[i]='TGG';nchange+=1
    else:nkeep+=1
  s=''.join(c);s=s if t.strand=='+' else s[::-1].translate(score.COMPLEMENT);new[t.contig][t.left-1:t.right]=s
 new={k:''.join(v) for k,v in new.items()};rows=[]
 for t in truth:
  s=new[t.contig][t.left-1:t.right];s=s if t.strand=='+' else s[::-1].translate(score.COMPLEMENT);kind=t.kind
  if kind=='cds' and (s[-3:] not in ('TAA','TAG') or any(s[i:i+3] in ('TAA','TAG') for i in range(0,len(s)-3,3))):kind='ignore'
  rows.append((t.contig,t.left,t.right,t.strand,kind))
 od=Path('derived_dev/rare_tga')/str(keep);od.mkdir(parents=True,exist_ok=True)
 with (od/'genome.fna').open('w') as f:
  for k,v in new.items():f.write('>'+k+'\n'+v+'\n')
 with (od/'truth.tsv').open('w') as f:
  f.write('contig\tleft\tright\tstrand\tkind\n')
  for t in rows:f.write('\t'.join(map(str,t))+'\n')
 out=Path('results/rare_tga')/str(keep);out.mkdir(parents=True,exist_ok=True)
 p=subprocess.run(['./genecaller/run.sh',str(od/'genome.fna'),str(out/'out.gff3'),'8'],capture_output=True,text=True,check=True);(out/'stderr.txt').write_text(p.stderr)
 print(keep,nkeep,nchange,p.stderr,dataclasses.asdict(score.score_one(od.parent,out.parent,od.parent,str(keep))),flush=True)
