import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np,pandas as pd
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':7.6,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':2.5,'ytick.major.size':2.5,'pdf.fonttype':42,'svg.fonttype':'none'})
blue='#126893';red='#bb4818';gray='#9eabb3';ink='#17232a'
mpl.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':ink,'axes.labelpad':3})
d=pd.read_csv('panel.csv'); modes=pd.read_csv('../link/modes.csv')
names=['Quercetin','Pyridostigmine','Rivastigmine','Galantamine','Varenicline']
ix=[d.index[d.drug.str.startswith(n)][0] for n in names]
f=plt.figure(figsize=(7.6,6.05))
def t(x,y,s,size=8,**kw):f.text(x,y,s,size=size,**kw)
def title(x,y,c,s):
 t(x,y,c,11,weight='bold');t(x+.032,y,s,9,weight='bold')
def save(name):
 for ext in ['png','svg','pdf']:f.savefig(name+'.'+ext,dpi=400)
t(.018,.953,'Can the α7 nicotinic receptor explain quercetin’s NRF2 response?',13,weight='bold')
title(.018,.886,'a','Quercetin docking to AChE')
title(.51,.886,'b','α7 chimera with epibatidine bound')
a=f.add_axes([.126,.643,.31,.188])
for i,s in enumerate(['fish','human','mouse']):
 v=modes.query("target==@s and compound=='quercetin' and rank==1 and batch=='poses'").score
 assert len(v)==3
 a.plot([min(v),max(v)],[2-i]*2,lw=.8,c=blue)
 a.scatter(v,2-i+np.array([-.145,0,.145]),s=16,color=blue,linewidth=.35,edgecolor='white')
a.set(yticks=[2,1,0],yticklabels=['Zebrafish','Human','Mouse'],ylim=(-.5,2.5),xlim=(-10.65,-8),xlabel='Vina score (kcal/mol)')
a.tick_params(axis='y',length=0)
a=f.add_axes([.666,.643,.298,.188])
p=pd.read_csv('poses.csv')
a.axvline(4,c='.4',ls='--',lw=.65)
for i,site in enumerate(['AB','BC']):
 v=p[(p.interface==site)&(p.site=='rim')&(p['mode']==1)]
 for j,g in enumerate(['E185','D160']):
  a.scatter(v[g],3-2*i-j+np.array([-.17,0,.17]),s=16,color=[blue,red][j],edgecolor='white',linewidth=.3)
a.set(yticks=range(4),yticklabels=['B–C  Asp160','B–C  Glu185','A–B  Asp160','A–B  Glu185'],xlim=(2,8),ylim=(-.5,3.5),xlabel='Nearest quercetin distance (Å)')
a.tick_params(axis='y',length=0)
t(.018,.533,'All nine top poses contacted the AChE gorge entrance.')
t(.51,.533,'No top pose was within 4 Å of both carboxylates.')
title(.018,.458,'c','Four genes induced by α7 stimulation')
title(.51,.458,'d','Mouse cortical screen, 218 compounds')
a=f.add_axes([.169,.166,.29,.237])
genes=['HMOX1','TXNRD1','GCLC','OSGIN1']
v=d.loc[ix,genes].to_numpy()
a.imshow(v,cmap=LinearSegmentedColormap.from_list('fc',[blue,'#f8f8f8',red]),vmin=-2.7,vmax=2.7,aspect='auto')
a.set(xticks=range(4),xticklabels=[g.capitalize() for g in genes],yticks=range(5),yticklabels=names)
a.tick_params(length=0,labelsize=7.6)
a.spines[['left','bottom']].set_visible(False)
for i,j in np.ndindex(v.shape):a.text(j,i,f'{v[i,j]:.2f}',ha='center',va='center',size=7.3,color='white' if abs(v[i,j])>1.8 else ink)
a=f.add_axes([.606,.166,.354,.237])
a.scatter(d.other15,d.panel,s=7,alpha=.8,c=gray,lw=0)
a.scatter(d.other15[ix],d.panel[ix],c=[red,blue,blue,blue,ink],s=21,edgecolor='white',lw=.4)
a.set(xlabel='Score for 15 other NRF2 targets',ylabel='Four-gene score',ylim=(-2.3,4.8))
a.text(.04,.86,'Spearman ρ = 0.92',transform=a.transAxes)
a.annotate('Quercetin',xy=(d.other15[ix[0]],d.panel[ix[0]]),xytext=(.746,.78),textcoords='axes fraction',color=red,arrowprops=dict(arrowstyle='-',lw=.6,color=red))
t(.018,.083,'Log2 RNA changes after 8 h relative to nine vehicles.')
t(.51,.083,'One sample per drug. Blue marks AChE inhibitors.')
t(.018,.026,'Quercetin ranked first for these four genes. Their response also tracked the broader NRF2 programme.',8.9,weight='bold')
save('Graphical-abstract')
from pathlib import Path
f=plt.figure(figsize=(7.6,3.05))
def atoms(name):
 lines=Path(name+'.pdbqt').read_text().split('ENDMDL')[0].splitlines()
 return np.array([[float(l[i:i+8]) for i in (30,38,46)] for l in lines if l.startswith('ATOM') and l.split()[-1]!='HD'])
lig=atoms('AEPJ')
prt=Path('pentamer.pdb').read_text().splitlines()
def res(code):
 return np.array([[float(l[i:i+8]) for i in (30,38,46)] for l in prt if code in l and l[12:16].strip() not in ['N','C','O']])
glu=res('GLU A 185');asp=res('ASP B 160')
origin=lig.mean(0)
ux=(asp.mean(0)+glu.mean(0))/2-origin;ux/=np.linalg.norm(ux)
uy=glu.mean(0)-asp.mean(0);uy-=ux@uy*ux;uy/=np.linalg.norm(uy)
uy=.83*uy+.55776*np.cross(ux,uy);uy/=np.linalg.norm(uy)
rot=np.stack([ux,uy],1)
for i,kind in enumerate(['pocket','rim']):
 title(.015+.5*i,.91,'ab'[i],['Vacant agonist pocket','Epibatidine retained'][i])
 a=f.add_axes([.015+i*.5,.123,.47,.72]);a.set_aspect('equal');a.axis('off')
 def draw(m,col,lw=1.9):
  v=(m-origin)@rot
  for j,k in zip(*np.where(np.triu(np.linalg.norm(m[:,None]-m[None,:],axis=2)<1.88,1))):
   a.plot(*v[[j,k]].T,c=col,lw=lw,solid_capstyle='round')
  a.scatter(*v.T,s=lw*6,c=col,edgecolor='white',lw=.25,zorder=3)
 draw(glu,ink,1.5);draw(asp,ink,1.5);draw(lig,gray if i==0 else blue)
 draw(atoms('A_'+kind+'_123'),red)
 a.set(xlim=(-5,20),ylim=(-7.6,7.6))
 a.text(11,6,'Glu185',fontsize=8);a.text(11,-6.8,'Asp160',fontsize=8)
 a.plot([-4,1],[-5.7,-5.7],c=ink,lw=1);a.text(-1.5,-6.95,'5 Å',ha='center')
t(.035,.033,'Quercetin',8,color=red,weight='bold');t(.194,.033,'Crystal reference',8,color='#697c85')
t(.534,.033,'Quercetin',8,color=red,weight='bold');t(.69,.033,'Bound epibatidine',8,color=blue)
save('Docking')
