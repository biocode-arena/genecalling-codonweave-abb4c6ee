#!/usr/bin/env python3
"""Measure the executable and use only the explicitly supplied mini scorer/data.
Run from the workspace containing genecaller/; outputs stay outside the tool.
"""
import argparse, dataclasses, importlib.util, json, os, statistics, subprocess, sys, time
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument('--data',type=Path,default=Path('../dev/mini'))
p.add_argument('--scorer',type=Path,default=Path('../score.py'))
p.add_argument('--tool',type=Path,default=Path('genecaller/run.sh'))
p.add_argument('--output',type=Path,default=Path('results/final'))
p.add_argument('--repeats',type=int,default=5)
p.add_argument('--threads',type=int,default=8)
a=p.parse_args()
spec=importlib.util.spec_from_file_location('authorized_dev_scorer',a.scorer)
sc=importlib.util.module_from_spec(spec);sys.modules[spec.name]=sc;spec.loader.exec_module(sc)
rows=[]
for d in sorted(a.data.iterdir()):
 if not (d/'genome.fna').is_file():continue
 out=a.output/d.name;out.mkdir(parents=True,exist_ok=True);times=[];rss=[];cpu=[];coordinates=None
 for k in range(a.repeats):
  with (out/f'run{k}.log').open('w') as log:
   begin=time.perf_counter()
   child=subprocess.Popen([str(a.tool.resolve()),str((d/'genome.fna').resolve()),str((out/'out.gff3').resolve()),str(a.threads)],stdout=log,stderr=log,close_fds=False)
   _,status,usage=os.wait4(child.pid,0);child.returncode=os.waitstatus_to_exitcode(status)
   elapsed=time.perf_counter()-begin
  if child.returncode:raise RuntimeError((d.name,child.returncode,(out/f'run{k}.log').read_text()))
  times.append(elapsed);rss.append(usage.ru_maxrss);cpu.append(usage.ru_utime+usage.ru_stime)
  genome=sc.read_genome(d/'genome.fna');pred=sc.read_predictions(out/'out.gff3',{k:len(v) for k,v in genome.items()})
  actual=sorted((g.contig,g.left,g.right,g.strand) for g in pred.valid)
  if coordinates is not None and coordinates!=actual:raise AssertionError('nondeterministic coordinates')
  coordinates=actual
  if pred.n_invalid:raise AssertionError('invalid coordinates')
 metrics=sc.score_one(a.data,a.output,a.data,d.name)
 row={'item':d.name,'wall_s_median':statistics.median(times),'wall_s_runs':times,'peak_rss_KiB_max':max(rss),'cpu_s_median':statistics.median(cpu),'predictions':len(coordinates),'invalid':0,**dataclasses.asdict(metrics)}
 rows.append(row);print(json.dumps(row),flush=True)
a.output.mkdir(parents=True,exist_ok=True)
(a.output/'metrics.json').write_text(json.dumps(rows,indent=2)+'\n')
print('mean_f1',statistics.mean(r['f1'] for r in rows),'sum_median_wall_s',sum(r['wall_s_median'] for r in rows))
