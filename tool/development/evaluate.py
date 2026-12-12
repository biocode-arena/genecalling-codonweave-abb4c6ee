import sys, time, json, subprocess, dataclasses, resource
from pathlib import Path
sys.path.insert(0,'..')
import score
label=sys.argv[1] if len(sys.argv)>1 else 'baseline'
root=Path('results')/label
root.mkdir(parents=True,exist_ok=True)
rows=[]
for d in sorted(Path('../dev/mini').iterdir()):
 od=root/d.name;od.mkdir(exist_ok=True)
 t=time.perf_counter()
 p=subprocess.run(['./genecaller/run.sh',str(d/'genome.fna'),str(od/'out.gff3'),'8'],text=True,capture_output=True)
 elapsed=time.perf_counter()-t
 (od/'stderr.txt').write_text(p.stderr)
 if p.returncode:print(p.stderr);raise RuntimeError(p.returncode)
 s=score.score_one(Path('../dev/mini'),root,Path('../dev/mini'),d.name)
 r={'item':d.name,'wall_s':elapsed,**dataclasses.asdict(s)}
 print(json.dumps(r),flush=True);rows.append(r)
(root/'metrics.json').write_text(json.dumps(rows,indent=2)+'\n')
print('mean',sum(r['f1'] for r in rows)/len(rows),'seconds',sum(r['wall_s'] for r in rows))
