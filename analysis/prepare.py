import pandas as pd, gzip,numpy as np,glob
def matrix(i):
 with gzip.open('GSE%d.gz'%i,'rt',encoding='latin1') as f:
  for l in f:
   if l.startswith('!Sample_title'):title=l.strip().replace('"','').split('\t')[1:]
   if l.startswith('!series_matrix_table_begin'):break
  df=pd.read_csv(f,sep='\t',index_col=0,comment='!')
  pd.DataFrame({'id':df.columns,'title':title}).to_csv(str(i)+'meta.csv',index=False)
  return df
with gzip.open('GPL570.gz','rt',encoding='latin1') as f:
 for l in f:
  if l.startswith('!platform_table_begin'):break
 a=pd.read_csv(f,sep='\t',usecols=[0,2],quoting=3,index_col=0,comment='!').iloc[:,0].dropna()
 a=a[~a.str.contains('/')]
def save(x,n):
 print(n,x.shape,np.nanpercentile(x,[0,25,50,95,100]),x.isna().sum().sum(),flush=True)
 x=x.dropna().groupby(level=0).mean()
 x.index.name='gene';x.to_csv(n+'.tsv',sep='\t',float_format='%.7g')
for i in [13899,48350,5281,139288]:
 d=matrix(i)
 if i==139288:
  g=pd.read_csv('ag.tsv',sep='\t',index_col=0);g=g[g.GENE_TYPE=='mRNA'].GENE_NAME.dropna();g=g[~g.index.duplicated()]
 else:
  g=a;d=np.log2(d.clip(lower=.01))
 d.index=g.reindex(d.index);save(d,str(i))
g=pd.read_csv('hgnc.tsv',sep='\t',usecols=['symbol','ensembl_gene_id'],quoting=3).dropna().set_index('ensembl_gene_id').symbol
d=pd.concat([pd.read_csv(p,sep='\t',index_col=0) for p in sorted(glob.glob('GSM*tsv.gz'))],axis=1);d.index=g[~g.index.duplicated()].reindex(d.index)
save(d,'116166')
