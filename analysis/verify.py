from itertools import combinations,product
import numpy as np,pandas as pd
def read(n):return pd.read_csv('results/'+n+'.csv')
tests=read('reversal');obs=read('projections');genes=read('signature_genes')
for q,x in obs.groupby('q'):
 t=tests.query("d=='Shared' and n==100 and q==@q").iloc[0]
 a=x.projection.values
 if q=='Monocyte':
  actual=a.mean();null=[np.mean(a*w) for w in product([-1,1],repeat=3)]
 else:
  g=x.group.values=='Quercetin'
  diff=lambda g:a[g].mean()-a[~g].mean()
  actual=diff(g);null=[diff(np.isin(np.arange(len(a)),i)) for i in combinations(range(len(a)),len(a)//2)]
 z=genes[genes.q==q]
 assert np.isclose(t.opposite,((z['set']=='up')==(z.logFC<0)).mean())
 assert np.isclose(t.score,actual) and np.isclose(t.p,np.mean(np.array(null)<=actual+1e-9))
 print(q,len(z),actual,t.p)
