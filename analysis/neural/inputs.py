import pandas as pd,numpy as np,gzip,csv,json
def meta(path):
 m={}
 for l in gzip.open(path,'rt'):
  if l.startswith('!Sample_'):
   row=next(csv.reader([l],delimiter='\t'));m[row[0][8:]]=row[1:]
 return pd.DataFrame({k:m[k] for k in ('title','geo_accession','description') if k in m})
h=pd.read_csv('../hom.tsv',sep='\t',usecols=[0,2,3,4],quoting=3)
m=h[h['NCBI Taxon ID']==10090].merge(h[h['NCBI Taxon ID']==9606],on='DB Class Key')
m=m[~m['DB Class Key'].duplicated(False)]
m=m[~m.Symbol_x.duplicated(False)&~m.Symbol_y.duplicated(False)]
m[['Symbol_x','Symbol_y','EntrezGene ID_x']].to_csv('orthologs.csv',index=False)
c=meta('cortex.gz')
c['key']=c.title.str.extract(r'\[([^]]+)\]$');c['drug']=c.title.str.split('[').str[0].str.strip()
x=pd.read_csv('cortical.gz',sep='\t',low_memory=False)
assert set(c.key)==set(x.columns[8:])
a=x.groupby('symbol')[c.key.tolist()].sum()
a.index=m.set_index('Symbol_x').Symbol_y.reindex(a.index)
a.dropna(axis=0,how='any').loc[lambda x:x.index.notna()].to_csv('cortex.tsv',sep='\t')
c.to_csv('cortex_meta.csv',index=False)
d=meta('GSE150803.gz')
n=pd.read_csv('neural.gz',sep='\t')
assert list(n.columns[2::2])==list(d.description)
d.to_csv('precursor_meta.csv',index=False)
for k,j in [('Differentiating',range(0,6)),('Proliferating',range(6,12))]:
 a=n.iloc[:,2::2].iloc[:,j].copy()
 a.index=m.set_index('EntrezGene ID_x').Symbol_y.reindex(n.GeneID)
 ok=(n.iloc[:,3::2].iloc[:,j]<.05).sum(axis=1)>=3
 a.groupby(level=0).mean().to_csv(k+'All.tsv',sep='\t')
 a[ok.values].groupby(level=0).mean().to_csv(k+'.tsv',sep='\t')
r=json.load(open('hits.json'))['result']
pd.DataFrame([{k:r[i][k] for k in ['accession','title','taxon']} for i in r['uids']]).to_csv('search.csv',index=False)
