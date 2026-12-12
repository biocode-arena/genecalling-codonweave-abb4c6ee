import sys,collections,json
from pathlib import Path
sys.path.insert(0,'..');import score
label=sys.argv[1] if len(sys.argv)>1 else 'baseline'
for d in sorted(Path('../dev/mini').iterdir()):
 g=score.read_genome(d/'genome.fna');truth=score.read_genes(d/'truth.tsv');counted={t.key:t for t in truth if t.kind in score.COUNTED_KINDS};pred=score.read_predictions(Path('results')/label/d.name/'out.gff3',{k:len(s) for k,s in g.items()})
 matched,fp=score.sort_predictions(pred.valid,g,counted,score.IntervalIndex((x for x in truth if x.kind=='ignore'),by_strand=True));miss=[t for k,t in counted.items() if k not in matched]
 print('\n',d.name,'miss',len(miss),'fp',len(fp))
 if len(miss)<25:
  for t in miss:
   s=g[t.contig][t.left-1:t.right];s=s if t.strand=='+' else s[::-1].translate(score.COMPLEMENT)
   overlap=[(p.left,p.right,p.strand, max(0,min(p.right,t.right)-max(p.left,t.left)+1)) for p in pred.valid if p.contig==t.contig and min(p.right,t.right)>=max(p.left,t.left)]
   print('FN',t.left,t.right,t.strand,len(s),s[:3],s[-3:],'overlap',overlap)
 print('FP',[(t.left,t.right,t.strand,t.right-t.left+1) for t in fp])
