from pathlib import Path
import random,sys
sys.path.insert(0,str(Path('..').resolve()))
import score
random.seed(7103)
for mode in ['short','long']:
 root=Path('experiments/data')/mode;root.mkdir(parents=True,exist_ok=True)
 fa=(root/'genome.fna').open('w');ts=(root/'truth.tsv').open('w');ts.write('contig\tleft\tright\tstrand\tkind\n')
 idx=0
 for item in ['i01','i02','i03','i04']:
  ip=Path('../dev/mini')/item;seq=score.read_genome(ip/'genome.fna');truth=score.read_genes(ip/'truth.tsv')
  # Keep code4 separate to avoid a confounding mixture of translation codes.
  if item=='i03':continue
  for name,s in seq.items():
   a=0
   while a<len(s)-100:
    L=random.randint(300,1500) if mode=='short' else random.randint(1000,30000)
    b=min(len(s),a+L);reverse=random.choice([False,True]);q=s[a:b]
    if reverse:q=q.translate(score.COMPLEMENT)[::-1]
    idx+=1;n=f'x{idx:06d}';fa.write('>'+n+'\n'+q+'\n')
    for g in truth:
     if g.contig!=name:continue
     l=max(a+1,g.left);r=min(b,g.right)
     if r<l:continue
     kind=g.kind
     if kind!='ignore':
      stopcut=(g.strand=='+' and g.right>b) or (g.strand=='-' and g.left<=a)
      startcut=(g.strand=='+' and g.left<=a) or (g.strand=='-' and g.right>b)
      if stopcut or (startcut and r-l+1<90):kind='ignore'
      elif startcut:kind='cds5p'
     st=g.strand
     if reverse:l,r,st=b-r+1,b-l+1,'-' if st=='+' else '+'
     else:l,r=l-a,r-a
     ts.write(f'{n}\t{l}\t{r}\t{st}\t{kind}\n')
    a=b
 fa.close();ts.close()
