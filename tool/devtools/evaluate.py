import sys
from pathlib import Path
sys.path.insert(0,str(Path('..').resolve()))
import score
for i in sorted(Path('../dev/mini').iterdir()):
 try:
  m=score.score_one(Path('../dev/mini'),Path(sys.argv[1] if len(sys.argv)>1 else 'experiments/base'),Path('../dev/mini'),i.name)
  print(i.name,' '.join(f'{k}={getattr(m,k):.4f}' for k in ['f1','precision','recall','start_acc','wrong_end_rate','shadow_rate','orphan_rate']))
 except Exception as e:print(i.name,e)
