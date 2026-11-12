from pathlib import Path
import random,sys,math
import numpy as np
sys.path.insert(0,str(Path('..').resolve()));import score
random.seed(812);rng=np.random.default_rng(812)
# Simulated high-GC coding structure laid into development coordinates.
# Overlapping genes are ignored here, since editing one can disrupt the other.
for item in ['i01','i02']:
 p=Path('../dev/mini')/item;out=Path('experiments/stress')/item;out.mkdir(parents=True,exist_ok=True)
 seq=score.read_genome(p/'genome.fna');truth=score.read_genes(p/'truth.tsv');tr=[g for g in truth if g.kind=='cds'];arr={n:rng.choice(list('ACGT'),len(s),p=[.165,.335,.335,.165]).tolist() for n,s in seq.items()};valid=[]
 for g in tr:
  if any(h is not g and h.contig==g.contig and min(h.right,g.right)>=max(h.left,g.left) for h in tr):continue
  s=seq[g.contig][g.left-1:g.right]
  if g.strand=='-':s=s.translate(score.COMPLEMENT)[::-1]
  q=list(s)
  for i in range(3,len(s)-3,3):
   while True:
    c=''.join(rng.choice(list('ACGT'),p=x) for x in [[.20,.23,.44,.13],[.25,.22,.25,.28],[.06,.44,.43,.07]])
    if c not in ['TAA','TAG','TGA']:break
   q[i:i+3]=c
  q=''.join(q)
  if g.strand=='-':q=q.translate(score.COMPLEMENT)[::-1]
  arr[g.contig][g.left-1:g.right]=list(q);valid.append(g.key)
 with (out/'genome.fna').open('w') as f:
  for n,s in arr.items():f.write('>'+n+'\n'+''.join(s)+'\n')
 with (out/'truth.tsv').open('w') as f:
  f.write('contig\tleft\tright\tstrand\tkind\n')
  for g in truth:f.write(f'{g.contig}\t{g.left}\t{g.right}\t{g.strand}\t'+('cds' if g.key in valid else 'ignore')+'\n')
