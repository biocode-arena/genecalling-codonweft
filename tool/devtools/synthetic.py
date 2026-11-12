from pathlib import Path
import sys,random
sys.path.insert(0,str(Path('..').resolve()));import score
random.seed(9182)
# Standard genetic code in T,C,A,G lexical order.
bases='TCAG';aas='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
code={a+b+c:aas[i*16+j*4+k] for i,a in enumerate(bases) for j,b in enumerate(bases) for k,c in enumerate(bases)}
syn={aa:[c for c,x in code.items() if x==aa] for aa in set(aas)}
for mode in ['highgc','tgasense','tagsense']:
 for item in ['i01','i02','i04']:
  ip=Path('../dev/mini')/item;dest=Path('experiments/synthetic')/f'{mode}_{item}';dest.mkdir(parents=True,exist_ok=True)
  seq=score.read_genome(ip/'genome.fna');tr=score.read_genes(ip/'truth.tsv');arr={n:list(s) for n,s in seq.items()};used={n:set() for n in seq}
  for g in sorted(tr,key=lambda g:g.right-g.left,reverse=True):
   if g.kind!='cds':continue
   s=seq[g.contig][g.left-1:g.right]
   if g.strand=='-':s=s.translate(score.COMPLEMENT)[::-1]
   for p in range(0,len(s)-2,3):
    cs=s[p:p+3];aa=code.get(cs)
    if not aa:continue
    if mode=='highgc':
     if p==0 or p>=len(s)-3:continue
     # GC-rich synonymous replacements; keep amino-acid sequence and stops.
     options=syn[aa];target=max(sum(x in 'GC' for x in c) for c in options)
     cs=random.choice([c for c in options if sum(x in 'GC' for x in c)==target]) if random.random()<.95 else cs
    elif mode=='tgasense':
     if p==len(s)-3 and cs=='TGA':cs='TAA'
     elif cs=='TGG' or (cs in ['GGA','GGG'] and random.random()<.25):cs='TGA'
    else:
     if p==len(s)-3 and cs=='TAG':cs='TAA'
     elif cs in ['CAA','CAG'] and random.random()<.8:cs='TAG'
    if g.strand=='+':ids=list(range(g.left-1+p,g.left-1+p+3))
    else:ids=list(range(g.right-p-1,g.right-p-4,-1));cs=cs.translate(score.COMPLEMENT)
    if any(i in used[g.contig] for i in ids):continue
    for pos,c in zip(ids,cs):arr[g.contig][pos]=c;used[g.contig].add(pos)
  with (dest/'genome.fna').open('w') as out:
   for n,a in arr.items():out.write('>'+n+'\n'+''.join(a)+'\n')
  (dest/'truth.tsv').write_text((ip/'truth.tsv').read_text())
