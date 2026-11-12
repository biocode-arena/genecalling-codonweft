from pathlib import Path
import sys,random
sys.path.insert(0,str(Path('..').resolve()));import score
random.seed(229)
for item in ['i01','i02','i04']:
 p=Path('../dev/mini')/item;d=Path('experiments/mixedcode')/item;d.mkdir(parents=True,exist_ok=True);ss=score.read_genome(p/'genome.fna');arr={n:list(s) for n,s in ss.items()};used={n:set() for n in ss}
 for g in sorted(score.read_genes(p/'truth.tsv'),key=lambda g:g.right-g.left,reverse=True):
  if g.kind!='cds' or g.left<len(ss[g.contig])*.3:continue
  s=ss[g.contig][g.left-1:g.right]
  if g.strand=='-':s=s.translate(score.COMPLEMENT)[::-1]
  for i in range(0,len(s)-2,3):
   c=s[i:i+3];new=c
   if c=='TAG' and i>=len(s)-3:new='TAA'
   elif c in ['CAG','CAA'] and random.random()<.8:new='TAG'
   if c==new:continue
   if g.strand=='+':ids=list(range(g.left-1+i,g.left-1+i+3))
   else:ids=list(range(g.right-i-1,g.right-i-4,-1));new=new.translate(score.COMPLEMENT)
   if any(x in used[g.contig] for x in ids):continue
   for pos,b in zip(ids,new):arr[g.contig][pos]=b;used[g.contig].add(pos)
 (d/'genome.fna').write_text(''.join('>'+n+'\n'+''.join(q)+'\n' for n,q in arr.items()));(d/'truth.tsv').write_text((p/'truth.tsv').read_text())
