#!/usr/bin/env python3
"""FASTA, coordinate, reverse-complement and thread determinism checks."""
from pathlib import Path
import argparse,subprocess,importlib.util,sys
p=argparse.ArgumentParser();p.add_argument('data',type=Path);p.add_argument('scorer',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
spec=importlib.util.spec_from_file_location('official_score',a.scorer);sc=importlib.util.module_from_spec(spec);sys.modules[spec.name]=sc;spec.loader.exec_module(sc)
run=Path(__file__).resolve().parents[1]/'run.sh';a.output.mkdir(parents=True,exist_ok=True)
for item in sorted(a.data.iterdir()):
 if not (item/'genome.fna').is_file():continue
 ss=sc.read_genome(item/'genome.fna');d=a.output/item.name;d.mkdir(exist_ok=True)
 def call(f,o,t):subprocess.run([str(run),str(f),str(o),str(t)],check=True,stderr=subprocess.DEVNULL)
 call(item/'genome.fna',d/'one.gff3',1);call(item/'genome.fna',d/'eight.gff3',8)
 assert (d/'one.gff3').read_bytes()==(d/'eight.gff3').read_bytes(),item.name+' threads differ'
 for out in ['one.gff3','eight.gff3']:
  pr=sc.read_predictions(d/out,{n:len(s) for n,s in ss.items()});assert pr.n_invalid==0
  keys=[g.key for g in pr.valid];assert len(keys)==len(set(keys))
 with (d/'reverse.fna').open('w') as f:
  for n,s in ss.items():
   f.write('>'+n+' descriptive header text\n');r=s.translate(sc.COMPLEMENT)[::-1].lower()
   f.write('\n'.join(r[i:i+71] for i in range(0,len(r),71))+'\n')
 call(d/'reverse.fna',d/'reverse.gff3',8)
 pr=sc.read_predictions(d/'eight.gff3',{n:len(s) for n,s in ss.items()});rr=sc.read_predictions(d/'reverse.gff3',{n:len(s) for n,s in ss.items()});assert rr.n_invalid==0
 fwd={(g.contig,g.left,g.right,g.strand) for g in pr.valid}
 rev={(g.contig,len(ss[g.contig])-g.right+1,len(ss[g.contig])-g.left+1,'+' if g.strand=='-' else '-') for g in rr.valid}
 agree=len(fwd&rev)/max(1,len(fwd|rev));print(item.name,'thread determinism: pass, valid rows: pass, reverse interval agreement:',round(agree,6),flush=True)
 assert agree>.95
# Ambiguous DNA and open contigs exercise fallback and internal unknown segments.
for name,sequence in [('ambiguous','N'*603),('open','GCG'*201),('short','ATG'*30+'TAA'),('broken','ATG'*60+'NNN'+'ATG'*40+'TAA')]:
 f=a.output/(name+'.fna');o=a.output/(name+'.gff3');f.write_text('>opaque name with spaces\n'+sequence.lower()+'\n');call(f,o,1)
 pr=sc.read_predictions(o,{'opaque':len(sequence)});assert pr.n_invalid==0 and len(pr.valid)>0
 print(name,'valid nonempty output: pass')
