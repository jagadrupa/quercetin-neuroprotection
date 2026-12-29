from pathlib import Path
import numpy as np,pandas as pd
def lines(t):return [l for l in t.splitlines() if l.startswith(('ATOM','HETATM')) and l.split()[-1] not in ('HD','H')]
def xyz(t):return np.array([[float(l[i:i+8]) for i in (30,38,46)] for l in t])
def dist(u,v):return np.linalg.norm(u[:,None]-v[None,:],axis=2)
protein=lines(Path('pentamer.pdb').read_text())
ids=np.array([l[21]+l[17:20]+l[22:26].strip() for l in protein])
res=[]
for p in sorted(Path('.').glob('?_*_*.pdbqt')):
 a,site,seed=p.stem.split('_');b=chr(ord(a)+1)
 ref=lines(Path(a+'EPJ.pdbqt').read_text())
 original=xyz(ref)
 for k,model in enumerate(p.read_text().split('MODEL ')[1:],1):
  at=lines(model);q=xyz(at);value=float(model.split('VINA RESULT:')[1].split()[0])
  rms=''
  if site=='control':
   assert [l[12:16] for l in at]==[l[12:16] for l in ref]
   rms=np.sqrt(np.mean(np.sum((q-original)**2,axis=1)))
  ds=dist(q,xyz(protein)).min(axis=0)
  side=lambda key:ds[(ids==key)&np.array([l[12:16].strip() in ['OE1','OE2','OD1','OD2'] for l in protein])].min()
  res.append([a+b,site,seed,k,value,rms,side(a+'GLU185'),side(b+'ASP160'),dist(q,original).min(),np.linalg.norm(q.mean(0)-original.mean(0)),','.join(sorted(set(ids[ds<=4])))])
d=pd.DataFrame(res,columns='interface site seed mode score rmsd E185 D160 EPJ_min EPJ_center contacts'.split())
d.to_csv('poses.csv',index=False)
print(d[d['mode']==1].round(2).drop(columns='contacts').to_string(index=False))
print(d[d['mode']==1].contacts.to_list()[::3])
