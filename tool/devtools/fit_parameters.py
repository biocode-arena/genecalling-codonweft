#!/usr/bin/env python3
"""Fit the two small numeric priors from the supplied mini development data.

This script is never run by build.sh or run.sh. The benchmark uses the saved
numeric parameters and then trains its main coding models on input DNA.
"""
import argparse
from pathlib import Path
import numpy as np

p=argparse.ArgumentParser()
p.add_argument('development_directory',type=Path)
p.add_argument('--output',type=Path,default=Path(__file__).resolve().parents[1])
a=p.parse_args()
counts=np.ones((3,64),dtype=float)*2
bg=np.ones(64,dtype=float)*6
codon_counts=np.ones(64,dtype=float)*10
complement=str.maketrans('ACGT','TGCA')
base={c:i for i,c in enumerate('ACGT')}
for directory in sorted(a.development_directory.iterdir()):
    if not (directory/'genome.fna').exists():
        continue
    seqs={}
    for line in (directory/'genome.fna').read_text().splitlines():
        if line.startswith('>'):
            name=line[1:].split()[0]
            seqs[name]=''
        else:
            seqs[name]+=line.strip().upper()
    for sequence in seqs.values():
        for sequence in (sequence,sequence.translate(complement)[::-1]):
            x=[base.get(c,-1) for c in sequence]
            for i in range(2,len(x)):
                if min(x[i-2:i+1])>=0:
                    bg[x[i-2]*16+x[i-1]*4+x[i]]+=1
    for line in (directory/'truth.tsv').read_text().splitlines()[1:]:
        name,left,right,strand,kind=line.split('\t')
        if kind!='cds':
            continue
        sequence=seqs[name][int(left)-1:int(right)]
        if strand=='-':
            sequence=sequence.translate(complement)[::-1]
        x=[base.get(c,-1) for c in sequence]
        for i in range(2,len(x)-3):
            if min(x[i-2:i+1])>=0:
                counts[i%3,x[i-2]*16+x[i-1]*4+x[i]]+=1
        for i in range(3,len(x)-3,3):
            if min(x[i:i+3])>=0:
                c=x[i]*16+x[i+1]*4+x[i+2]
                if c not in (48,50,56):
                    codon_counts[c]+=1
codon_counts[[48,50,56]]=0
coding=counts.reshape(3,16,4)
coding/=coding.sum(axis=2,keepdims=True)
background=bg.reshape(16,4)
background/=background.sum(axis=1,keepdims=True)
ratio=coding/background
a.output.mkdir(parents=True,exist_ok=True)
with (a.output/'prior.txt').open('w') as out:
    for row in ratio.reshape(3,64):
        out.write(' '.join(f'{x:.7f}' for x in row)+'\n')
np.savetxt(a.output/'codon_prior.txt',codon_counts[None],fmt='%.2f')
