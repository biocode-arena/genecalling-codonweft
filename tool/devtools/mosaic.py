#!/usr/bin/env python3
"""Make a development-only composition-shift stress test from stress.py output."""
from pathlib import Path
import random,sys
sys.path.insert(0,str(Path('..').resolve()));import score
random.seed(1993)
for item in ['i01','i02']:
 p=Path('experiments/stress')/item;dev=Path('../dev/mini')/item;d=Path('experiments/mosaic')/item;d.mkdir(parents=True,exist_ok=True)
 ss=score.read_genome(p/'genome.fna');orig=score.read_genome(dev/'genome.fna');arr={n:list(s) for n,s in ss.items()};foreign=[]
 for g in score.read_genes(p/'truth.tsv'):
  if g.kind!='cds' or random.random()>.25:continue
  arr[g.contig][g.left-1:g.right]=orig[g.contig][g.left-1:g.right];foreign.append(f'{g.contig}\t{g.strand}\t{g.stop}\n')
 (d/'genome.fna').write_text(''.join('>'+n+'\n'+''.join(s)+'\n' for n,s in arr.items()));(d/'truth.tsv').write_text((p/'truth.tsv').read_text());(d/'foreign.tsv').write_text(''.join(foreign))
