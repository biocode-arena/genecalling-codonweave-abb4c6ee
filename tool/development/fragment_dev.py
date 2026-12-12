import sys,random,collections
from pathlib import Path
sys.path.insert(0,'..');import score
rng=random.Random(1749)
for mode,low,high in [('medium',1000,30000),('short',300,1500)]:
 root=Path('derived_dev')/mode
 for label,items in [('std',['i01','i02','i04']),('alt',['i03'])]:
  od=root/label;od.mkdir(parents=True,exist_ok=True);seqs={};truth=[];serial=0
  for item in items:
   d=Path('../dev/mini')/item;genome=score.read_genome(d/'genome.fna');ts=score.read_genes(d/'truth.tsv')
   for ct,s in genome.items():
    a=0
    while a<len(s):
     b=min(len(s),a+rng.randint(low,high));rev=rng.choice([True,False]);serial+=1;name=f's{serial:06d}';frag=s[a:b];n=b-a
     seqs[name]=frag[::-1].translate(score.COMPLEMENT) if rev else frag
     for t in ts:
      if t.contig!=ct or t.left>b or t.right<=a:continue
      l=max(a,t.left-1)-a+1;r=min(b,t.right)-a;kind=t.kind
      stopinside=a<t.stop<=b
      if kind in score.COUNTED_KINDS:
       if not stopinside or r-l+1<90:kind='ignore'
       elif not a<t.start<=b:kind='cds5p'
      strand=t.strand
      if rev:l,r=n-r+1,n-l+1;strand='-' if strand=='+' else '+'
      truth.append((name,l,r,strand,kind))
     a=b
  with (od/'genome.fna').open('w') as f:
   for name,s in seqs.items():f.write('>'+name+'\n'+s+'\n')
  with (od/'truth.tsv').open('w') as f:
   f.write('contig\tleft\tright\tstrand\tkind\n')
   for t in truth:f.write('\t'.join(map(str,t))+'\n')
  print(mode,label,len(seqs),sum(map(len,seqs.values())),collections.Counter(t[-1] for t in truth))
