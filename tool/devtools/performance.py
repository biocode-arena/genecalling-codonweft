#!/usr/bin/env python3
"""Scale fragmented development DNA to 16 Mb and measure a fresh caller process."""
from pathlib import Path
import os,time,resource

source=Path('experiments/data/short/genome.fna')
out=Path('experiments/performance');out.mkdir(parents=True,exist_ok=True)
blocks=source.read_text().split('>')[1:]
with (out/'genome.fna').open('w') as f:
 for repeat in range(12):
  for block in blocks:
   head,sequence=block.split('\n',1);f.write(f'>r{repeat}_{head}\n{sequence}')
runner=Path(__file__).resolve().parents[1]/'run.sh'
t=time.perf_counter();pid=os.fork()
if pid==0:os.execl(str(runner),str(runner),str(out/'genome.fna'),str(out/'out.gff3'),'8')
_,status,usage=os.wait4(pid,0)
assert status==0
print(f'wall_s={time.perf_counter()-t:.4f} peak_ram_MiB={usage.ru_maxrss/1024:.2f} cpu_s={usage.ru_utime+usage.ru_stime:.4f}')
rows=0;names={};name=''
for line in (out/'genome.fna').read_text().splitlines():
 if line.startswith('>'):name=line[1:].split()[0];names[name]=0
 else:names[name]+=len(line.strip())
for line in (out/'out.gff3').read_text().splitlines():
 if line.startswith('#'):continue
 r=line.split('\t');left,right=int(r[3]),int(r[4]);assert r[0] in names and 1<=left<=right<=names[r[0]] and (right-left+1)%3==0;rows+=1
print(f'bases={sum(names.values())} contigs={len(names)} valid_CDS={rows}')
