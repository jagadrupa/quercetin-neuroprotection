import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':3,'ytick.major.size':3,'pdf.fonttype':42,'svg.fonttype':'none'})
blue='#00669d';red='#b1431c';gray='#a2acb3'
f=plt.figure(figsize=(7.25,5.45))
def heading(x,y,l,t):
 f.text(x,y,l,weight='bold',size=11);f.text(x+.033,y,t,size=8.9,weight='bold')
f.text(.018,.952,'Does quercetin reverse the Alzheimer’s expression signature in mouse neural cells?',weight='bold',size=11.3)
f.text(.018,.908,'Human hippocampus   •   100 genes higher and 100 lower in Alzheimer’s disease (AD)   •   One-to-one mouse orthologues',size=8)
d=pd.read_csv('ROS_order.csv')
for i,(k,txt,ylab) in enumerate([('score','AD signature reversal','AD signature score'),('ROS','Oxidative stress response','Mean expression score')]):
 x=.018+.498*i;heading(x,.844,'ab'[i],txt)
 ax=f.add_axes([x+.069,.556,.377,.235]);a=d.sort_values(k,ascending=i==0).reset_index(drop=True)
 idx=a.index[a.drug=='Quercetin'][0];rank=idx+1;v=a.loc[idx,k]
 ax.axhline(0,c='.65',ls='--',lw=.6);ax.scatter(np.arange(1,219),a[k],s=7,c=gray,lw=0)
 ax.scatter(rank,v,c=red,s=29,zorder=5,lw=.5,edgecolors='black')
 ax.set(xlim=(-6,224),xticks=[1,50,100,150,218],xlabel='Compound rank',ylabel=ylab)
 ax.annotate('Quercetin  '+str(rank)+'/218',(rank,v),xytext=(.05 if not i else .29,.84),textcoords='axes fraction',color=red,arrowprops=dict(arrowstyle='-',color=red,lw=.7),size=8)
f.text(.018,.439,'Primary mouse cortical cultures, 8 h exposure. Each point represents one treated sample compared with nine vehicle controls.',size=7.7)
heading(.018,.373,'c','Hippocampal neural precursors')
heading(.525,.373,'d','Selected stress-response genes')
ax=f.add_axes([.16,.133,.295,.19]);z=pd.read_csv('permutations.csv')
for j,k in enumerate(['Differentiating','Proliferating']):
 a=z[z.k==k].perm.values;y=1-j;ax.scatter(a,y+np.linspace(-.15,.15,len(a)),s=11,lw=0,color=gray)
 s=pd.read_csv('reversal.csv').query('k==@k and n==100 and d=="Shared"').iloc[0]
 ax.scatter(s.score,y+np.linspace(-.15,.15,len(a))[np.argmin(abs(a-s.score))],s=30,color=blue,zorder=4,edgecolors='black',lw=.5)
 ax.text(.97,y+.25,'P = %.2f'%s.p,transform=ax.get_yaxis_transform(),ha='right',size=7.3)
ax.set(yticks=[0,1],yticklabels=['Proliferating','Differentiating'],ylim=(-.36,1.53),xlabel='AD signature score')
ax.axvline(0,c='.4',ls='--',lw=.6)
ax=f.add_axes([.617,.133,.354,.19])
for i,k in enumerate(['Differentiating','Proliferating']):
 a=pd.read_csv(k+'_limma.csv').set_index('gene')
 for j,g in enumerate(['HMOX1','NQO1','GCLC']):
  z1=a.loc[g];v=z1.logFC;ax.errorbar(v,2-j+.105-i*.21,xerr=z1['CI.R']-v,fmt='o' if i==0 else 's',ms=4,c=[blue,red][i],lw=.9,label=k if j==0 else None)
ax.set(yticks=[2,1,0],yticklabels=['HMOX1','NQO1','GCLC'],xlabel='Quercetin effect (log2 fold change)',xlim=(0,2.8),ylim=(-.4,2.4))
ax.legend(loc='lower left',bbox_to_anchor=(-.13,.98),ncol=2,frameon=False,fontsize=7,handlelength=1,columnspacing=1)
f.text(.018,.026,'Blue points in c mark the observed scores among 20 label assignments. Negative scores indicate opposition to AD.',size=7.8)
for ext in ['pdf','png','svg']:f.savefig('Graphical-abstract.'+ext,dpi=420)
