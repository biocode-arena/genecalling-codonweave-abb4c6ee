import sys,subprocess,time,dataclasses,os,json
from pathlib import Path
sys.path.insert(0,'..');import score
out=Path('results/loo_final');out.mkdir(parents=True,exist_ok=True);rows=[]
for d in sorted(Path('../dev/mini').iterdir()):
 prior=out/(d.name+'_prior.txt');subprocess.run(['python3','genecaller/fit_prior.py','../dev/mini',str(prior),'--exclude',d.name],check=True)
 od=out/d.name;od.mkdir(exist_ok=True);t=time.perf_counter();ret=subprocess.run(['./genecaller/run.sh',str(d/'genome.fna'),str(od/'out.gff3'),'8'],env={**os.environ,'CW_PRIORFILE':str(prior)},capture_output=True,text=True,check=True);elapsed=time.perf_counter()-t;(od/'stderr.txt').write_text(ret.stderr)
 r={'item':d.name,'wall_s':elapsed,**dataclasses.asdict(score.score_one(Path('../dev/mini'),out,Path('../dev/mini'),d.name))};rows.append(r);print(r,flush=True)
(out/'metrics.json').write_text(json.dumps(rows,indent=2)+'\n')
