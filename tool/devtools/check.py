#!/usr/bin/env python3
"""Run the supplied development items with the official scorer (development only)."""
import argparse
import importlib.util
from pathlib import Path
import subprocess
import sys
import time

p=argparse.ArgumentParser()
p.add_argument('data',type=Path)
p.add_argument('scorer',type=Path)
p.add_argument('output',type=Path)
p.add_argument('--threads',type=int,default=8)
a=p.parse_args()
spec=importlib.util.spec_from_file_location('official_score',a.scorer)
score=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=score
spec.loader.exec_module(score)
runner=Path(__file__).resolve().parents[1]/'run.sh'
for item in sorted(a.data.iterdir()):
    if not (item/'genome.fna').is_file():
        continue
    out=a.output/item.name
    out.mkdir(parents=True,exist_ok=True)
    t=time.perf_counter()
    subprocess.run([str(runner),str(item/'genome.fna'),str(out/'out.gff3'),str(a.threads)],check=True)
    wall=time.perf_counter()-t
    m=score.score_one(a.data,a.output,a.data,item.name)
    print(item.name,f'wall_s={wall:.4f}',*(f'{k}={getattr(m,k):.6f}' for k in ['f1','precision','recall','start_acc','wrong_end_rate','shadow_rate','orphan_rate']),flush=True)
