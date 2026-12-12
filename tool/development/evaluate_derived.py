import sys,time,subprocess,json,dataclasses
from pathlib import Path
sys.path.insert(0,'..');import score
label=sys.argv[1]
rows=[]
for mode in ['medium','short']:
 data=Path('derived_dev')/mode;out=Path('results')/label/mode
 for item in ['std','alt']:
  od=out/item;od.mkdir(parents=True,exist_ok=True);t=time.perf_counter()
  p=subprocess.run(['./genecaller/run.sh',str(data/item/'genome.fna'),str(od/'out.gff3'),'8'],text=True,capture_output=True)
  elapsed=time.perf_counter()-t;(od/'stderr.txt').write_text(p.stderr)
  if p.returncode:raise RuntimeError(p.stderr)
  r={'mode':mode,'item':item,'wall_s':elapsed,**dataclasses.asdict(score.score_one(data,out,data,item))};print(json.dumps(r),flush=True);rows.append(r)
(Path('results')/label/'derived_metrics.json').write_text(json.dumps(rows,indent=2)+'\n')
