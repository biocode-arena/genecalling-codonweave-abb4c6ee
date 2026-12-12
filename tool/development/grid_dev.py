import sys,subprocess,time,json,itertools,os,dataclasses
from pathlib import Path
sys.path.insert(0,'..');import score
root=Path('results/grid');root.mkdir(parents=True,exist_ok=True)
items=list(sorted(Path('../dev/mini').iterdir()))
data={d.name:(score.read_genome(d/'genome.fna'),score.read_genes(d/'truth.tsv')) for d in items}
rows=[]
for prior,trainmin,iters in itertools.product([32,128,512,2048],[180,300,450],[2,3]):
 label=f'p{prior}_t{trainmin}_i{iters}';out=root/label;out.mkdir(exist_ok=True);env={**os.environ,'CW_PRIOR':str(prior),'CW_TRAINMIN':str(trainmin),'CW_ITERS':str(iters)}
 vals=[];wall=0
 for d in items:
  op=out/(d.name+'.gff3');t=time.perf_counter();p=subprocess.run(['./genecaller/run.sh',str(d/'genome.fna'),str(op),'8'],env=env,text=True,capture_output=True,check=True);wall+=time.perf_counter()-t
  g,truth=data[d.name];s=score.score_item(g,truth,None,score.read_predictions(op,{k:len(s) for k,s in g.items()}));vals.append(dataclasses.asdict(s))
 r={'label':label,'prior':prior,'trainmin':trainmin,'iters':iters,'wall':wall,'f1':[v['f1'] for v in vals],'start':[v['start_acc'] for v in vals]};rows.append(r)
(root/'metrics.json').write_text(json.dumps(rows,indent=2)+'\n')
for r in sorted(rows,key=lambda x:sum(x['f1']),reverse=True)[:12]:print(r)
