import pandas as pd,numpy as np,gzip
orth=pd.read_csv('../orthologs.csv').set_index('Symbol_x').Symbol_y
ref=pd.read_csv('refGene.gz',sep='\t',header=None,usecols=[1,12]).drop_duplicates()
hits=pd.read_csv('hits.tsv',sep='\t',header=None).merge(ref,on=1)[[0,12]].drop_duplicates()
hip=hits[~hits[0].duplicated(False)].set_index(0)[12]
pfc=pd.read_csv('29456.tsv',sep='\t',usecols=['ID','GENE_SYMBOL','REFSEQ'],quoting=3)
pfc=pfc[pfc.REFSEQ.str.startswith('NM_',na=False)].set_index('ID').GENE_SYMBOL.dropna()
for source,ids in [('ko',hip),('pfc',pfc)]:
 with gzip.open(source+'.gz','rt') as f:
  for l in f:
   if l.startswith('!series_matrix_table_begin'):break
  x=pd.read_csv(f,sep='\t',index_col=0,comment='!')
 x=x.loc[x.index.isin(ids.index)]
 x['mouse']=ids.reindex(x.index)
 x['human']=x.mouse.map(orth)
 x.dropna().to_csv(source+'_probes.csv')
 a=x.groupby('human').mean(numeric_only=True);print(source,x.shape,a.shape,a.reindex(['NFE2L2','HMOX1','NQO1','GCLC']))
 a.to_csv(source+'.tsv',sep='\t')
t=pd.read_csv('mouse.tsv',sep='\t',header=None)
t=t[t[0]=='Nfe2l2'].copy();t['human']=t[1].map(orth)
t['included']=(t[2]=='Activation')&~t[1].isin(t.loc[t[2]=='Repression',1])&t.human.notna()
t.to_csv('targets.csv',index=False)
print(t[t.included].human.tolist())
