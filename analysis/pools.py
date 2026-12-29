import pandas as pd,numpy as np,gzip
cov=pd.read_csv('covariates.csv.gz',index_col=0)
lab=cov.index.str.split('_',n=1).str[1]+'_'+cov.iloc[:,1]
mouse={'WT-Hip-4m-S185':'04_WT','Untreated-Hip-4m-S186':'04_AD','Wt-Hip-7m-S341':'07_WT','Untreated-Hip-7m-S343':'07_AD','Wt-Hip-10m-S124':'10_WT','Untreated-Hip-10m-S135':'10_AD','HipR-WT-G1-13m':'13_WT','HipR-AD-G1-13m':'13_AD','HipR-WT-G2-14m':'14_WT','HipR-AD-G2-14m':'14_AD'}
for species,file,sep in [('human','counts',','),('mouse','astro',';')]:
 f=gzip.open(file+'.csv.gz','rt')
 ids=gzip.open(file+'.csv.gz','rt').readline().strip().replace('"','').split(sep)[1:]
 labels=lab.loc[ids].values if species=='human' else np.array([mouse.get(s.rsplit('_',1)[0],'skip') for s in ids])
 names=sorted(set(labels)-{'skip'})
 groups=[np.where(labels==n)[0] for n in names]
 print(species,[(n,len(g)) for n,g in zip(names,groups)])
 with open(species+'.tsv','w') as out:
  print('gene',*names,sep='\t',file=out)
  next(f)
  for l in f:
   gene,x=l.split(sep,1)
   a=np.fromstring(x,sep=sep)
   assert len(a)==len(ids)
   print(gene.strip('"'),*[int(a[g].sum()) for g in groups],sep='\t',file=out)
