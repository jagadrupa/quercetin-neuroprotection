import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np,pandas as pd
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':7.6,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':2.5,'ytick.major.size':2.5,'pdf.fonttype':42,'svg.fonttype':'none'})
blue='#126893';red='#bb4818';gray='#9eabb3';ink='#17232a'
mpl.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':ink,'axes.labelpad':3})
d=pd.read_csv('comparison.csv'); modes=pd.read_csv('modes.csv')
names=['Quercetin','Rivastigmine','Pyridostigmine','Galantamine']
ix=[d.index[d.drug.str.startswith(n)][0] for n in names]
f=plt.figure(figsize=(7.6,6.05))
def t(x,y,s,size=8,**kw):f.text(x,y,s,size=size,**kw)
def title(x,y,c,s):
 t(x,y,c,11,weight='bold');t(x+.032,y,s,9,weight='bold')
def save(name):
 for ext in ['png','svg','pdf']:f.savefig(name+'.'+ext,dpi=400)
t(.018,.953,'Does acetylcholinesterase inhibition explain the NRF2 response to quercetin?',12,weight='bold')
title(.018,.886,'a','Quercetin docking to AChE')
title(.504,.886,'b','NRF2 targets in mouse cortical cultures')
a=f.add_axes([.126,.643,.31,.188])
for i,s in enumerate(['fish','human','mouse']):
 v=modes.query("target==@s and compound=='quercetin' and rank==1 and batch=='poses'").score
 assert len(v)==3
 a.plot([min(v),max(v)],[2-i]*2,lw=.8,c=blue)
 a.scatter(v,2-i+np.array([-.145,0,.145]),s=16,color=blue,linewidth=.35,edgecolor='white')
a.set(yticks=[2,1,0],yticklabels=['Zebrafish','Human','Mouse'],ylim=(-.5,2.5),xlim=(-10.65,-8),xlabel='Vina score (kcal/mol)')
a.tick_params(axis='y',length=0)
a=f.add_axes([.666,.643,.298,.188])
a.axvline(0,c=gray,lw=.7,ls='--')
for j,i in enumerate(ix):
 row=d.loc[i]; col=red if j==0 else blue
 a.plot([0,row.score],[3-j]*2,lw=1,c=col)
 a.scatter(row.score,3-j,c=col,s=23)
 a.text(row.score+.085,3-j,str(int(row['rank']))+'/218',va='center',fontsize=7.6,color=col)
a.set(yticks=[3,2,1,0],yticklabels=names,xlim=(-.41,2.08),ylim=(-.5,3.5),xticks=[0,.5,1,1.5],xlabel='Mean target score relative to vehicle')
a.tick_params(axis='y',length=0)
t(.018,.532,'All nine top poses contacted the gorge entrance.',8)
t(.504,.532,'One sample per compound after 8 h of exposure.',8)
title(.018,.462,'c','Across 218 compounds')
title(.504,.462,'d','After marker and library adjustment')
def adj(y):
 X=np.column_stack([pd.get_dummies(d.prefix,dtype=float),d.neuralRank])
 return y-X@np.linalg.lstsq(X,y,rcond=None)[0]
for j,x in enumerate([.115,.607]):
 a=f.add_axes([x,.188,.34,.222])
 u,v=d.ACHE.rank(),d.score.rank()
 if j:u,v=adj(u),adj(v)
 a.scatter(u,v,s=7,c=gray,alpha=.75,linewidth=0)
 a.scatter(u.iloc[ix],v.iloc[ix],c=[red,blue,blue,blue],s=25,edgecolor='white',lw=.5,zorder=5)
 xx=np.array([min(u),max(u)])
 a.plot(xx,np.polyval(np.polyfit(u,v,1),xx),lw=1,color=ink)
 a.set(xlabel='Ache RNA rank'+(' residual' if j else ''),ylabel='NRF2 score rank'+(' residual' if j else ''))
 a.text(.05,.90 if j else .06,('Partial r' if j else 'Spearman ρ')+' = '+format(np.corrcoef(u,v)[0,1],'.2f').replace('-','−'),transform=a.transAxes,fontsize=8,bbox=dict(fc='white',ec='none',pad=1))
t(.018,.09,'Quercetin',8,color=red,weight='bold');t(.127,.09,'Cholinesterase inhibitors',8,color=blue,weight='bold');t(.354,.09,'Other compounds',8,color='#627780')
t(.018,.035,'The RNA association weakened after adjustment. AChE activity and NRF2 protein were not assayed here.',8.5,weight='bold')
save('Graphical-abstract')
f=plt.figure(figsize=(7.6,3.3))
title(.016,.926,'a','Cortical RNA changes after 8 h')
title(.542,.926,'b','Association with NRF2 target score')
a=f.add_axes([.156,.162,.33,.64])
genes=['ACHE','HMOX1','SRXN1','SLC7A11','TXNRD1','NQO1','GCLC']
v=d.loc[ix,genes].to_numpy()
cmap=LinearSegmentedColormap.from_list('fold',[blue,'#f9f9f9',red])
a.imshow(v,cmap=cmap,vmin=-2,vmax=2,aspect='auto')
a.set(yticks=range(4),yticklabels=names,xticks=range(7),xticklabels=[g.capitalize() for g in genes])
a.tick_params(length=0,labelsize=7.3)
a.set_xticklabels([g.capitalize() for g in genes],rotation=35,ha='right')
for i in range(4):
 for j in range(7):a.text(j,i,f'{v[i,j]:.2f}',ha='center',va='center',fontsize=6.9,color='white' if abs(v[i,j])>1.2 else ink)
a.axvline(.5,color='k',lw=.6)
a=f.add_axes([.638,.20,.333,.6])
sp=pd.read_csv('specificity.csv')
a.hist(sp.rho,bins=np.linspace(-1,1,41),color='#a9bac4',edgecolor='white',lw=.45)
r=sp.query("gene=='ACHE'").rho.iloc[0]
a.axvline(r,c=red,lw=1)
a.text(r+.045,a.get_ylim()[1]*.91,'Ache  −0.63',color=red)
a.set(xlabel='Spearman correlation',ylabel='Number of genes',xlim=(-1,1))
save('Specificity')
