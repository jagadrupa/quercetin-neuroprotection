import pandas as pd,numpy as np,itertools
for f,col,asc,expected in [('drug_order','score',True,103),('ROS_order','ROS',False,1)]:
 d=pd.read_csv(f+'.csv').sort_values(col,ascending=asc)
 assert len(d)==218 and d.iloc[expected-1].drug=='Quercetin'
for name in ['Differentiating','Proliferating']:
 x=pd.read_csv(name+'.tsv',sep='\t',index_col=0)
 h=pd.read_csv('../results/hippocampus.csv');h=h[h.agree]
 u=h.nlargest(100,'mean_t').gene;l=h.nsmallest(100,'mean_t').gene
 z=x.sub(x.mean(axis=1),axis=0).div(x.std(axis=1),axis=0)
 y=(z[z.index.isin(u)].mean()-z[z.index.isin(l)].mean()).values
 def score(j):
  mask=np.isin(range(6),j);return y[mask].mean()-y[~mask].mean()
 s=score([2,4,5]);p=np.mean([score(t)<=s+1e-8 for t in itertools.combinations(range(6),3)])
 r=pd.read_csv('reversal.csv').query('d=="Shared" and n==100 and k==@name').iloc[0]
 assert np.allclose([s,p],[r.score,r.p]);print(name,s,p)
