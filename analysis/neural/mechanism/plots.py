import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np,pandas as pd
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':7.6,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':2.5,'ytick.major.size':2.5,'pdf.fonttype':42,'svg.fonttype':'none'})
blue='#126494';red='#b54922';green='#007866';gray='#adb6bd'
def read(n):return pd.read_csv(n+'.csv')
def save(n):
 for ext in ['pdf','svg','png']:f.savefig(n+'.'+ext,dpi=400)
def txt(x,y,s,z=8,**kw):f.text(x,y,s,fontsize=z,**kw)
def panel(x,y,l,s):
 txt(x,y,l,11,weight='bold');txt(x+.033,y,s,8.7,weight='bold')
def arrow(x,X,y):
 f.add_artist(mpl.patches.FancyArrowPatch((x,y),(X,y),transform=f.transFigure,arrowstyle='->',mutation_scale=9,lw=.9))
g=read('genes');r=read('ranks');sm=read('samples')
f=plt.figure(figsize=(7.25,5.65))
txt(.02,.95,'How might quercetin protect neurons from oxidative injury?',12.7,weight='bold')
txt(.02,.896,'Proposed sequence across injury models',8,weight='bold')
for x,s in zip([.085,.33,.61,.884],['Quercetin\npretreatment','NRF2 enters the nucleus\nGlutathione rises','Less mitochondrial injury\nLess cytochrome c release','Less caspase-3 activity\nFewer signs of apoptosis']):
 txt(x,.825,s,8,ha='center',va='center')
for x,X in [(.156,.208),(.448,.48),(.751,.775)]:arrow(x,X,.824)
txt(.02,.742,'No single experiment tested the entire sequence. The arrows indicate a hypothesis.',7.6,color='#444444')
panel(.018,.68,'a','NRF2 targets in mouse cortical cultures')
a=f.add_axes([.094,.434,.337,.19])
d=r[r.set=='NRF2'].sort_values('rank')
q=d[d.drug=='Quercetin'].iloc[0]
a.scatter(d['rank'],d.score,s=6,c=gray,lw=0);a.axhline(0,c='.55',lw=.55,ls='--')
a.scatter(q['rank'],q.score,s=26,c=red,zorder=4)
a.annotate('Quercetin, 3rd of 218',(q['rank'],q.score),xytext=(.27,.87),textcoords='axes fraction',color=red,arrowprops=dict(arrowstyle='-',color=red,lw=.65))
a.set(xlim=(-6,225),xticks=[1,50,100,150,218],xlabel='Compound rank',ylabel='Mean target score')
panel(.49,.68,'b','Mouse hippocampal precursor cells')
a=f.add_axes([.657,.434,.315,.19])
for j,(k,l,c) in enumerate([('Differentiating','Differentiating',blue),('Proliferating','Proliferating',red)]):
 t=g[g.model==k].set_index('gene').loc[['HMOX1','NQO1','GCLC','BAX','CASP3']]
 a.errorbar(t.logFC,np.arange(5)[::-1]+.115-j*.23,xerr=t['CI.R']-t.logFC,fmt='os'[j],color=c,lw=.8,ms=3,label=l)
a.set(yticks=range(5),yticklabels=['Casp3','Bax','Gclc','Nqo1','Hmox1'],xlabel='RNA change (log2 fold)',xlim=(-.4,2.7),ylim=(-.48,4.48))
a.axvline(0,lw=.6,c='.55',ls='--');a.legend(loc='lower left',bbox_to_anchor=(-.36,1),ncol=2,handlelength=1,columnspacing=1,frameon=False,fontsize=7,borderaxespad=0)
panel(.018,.302,'c','Rat neurons challenged with amyloid-β')
a=f.add_axes([.194,.093,.263,.159]);a.axis('off');a.set(xlim=(0,4),ylim=(0,4))
for i,row in read('dose').iterrows():
 a.text(i+.5,4.03,str(row.dose_uM)+' µM',ha='center',va='bottom',size=7)
 for j,col in enumerate(['protein_carbonyls','lipid_HNE','MTT_rescue','morphology']):
  pos=row[col] in ['lower','yes','improved']
  a.add_patch(plt.Rectangle((i,3-j),1,1,facecolor='#d9eee8' if pos else '#f1e3dd',ec='white',lw=1))
  a.text(i+.5,3.5-j,[['Lower','Higher'],['Lower','Higher'],['Yes','No'],['Yes','No']][j][int(not pos)],ha='center',va='center',size=7)
for j,l in enumerate(['Protein oxidation','Lipid damage','Viability rescue','Improved shape']):a.text(-.1,3.5-j,l,ha='right',va='center',size=7.4)
panel(.49,.302,'d','Rat hippocampus after aluminium exposure')
for j,s in enumerate(['Mitochondria showed less swelling and crista loss.','Less cytochrome c moved into the cytosol.','Caspase-3 activation and DNA fragmentation fell.']):
 txt(.525,.235-.057*j,s,7.55)
txt(.02,.036,'a,b  Reanalysed expression data.   c,d  Published injury experiments (Ansari et al., 2009 and PMID 26944603).',7.3,color='#333333')
save('Graphical-abstract')
f=plt.figure(figsize=(7.25,5.1))
panel(.015,.95,'a','Quercetin exposure and Nrf2 deletion')
panel(.535,.95,'b','NRF2 target scores by sample')
models=['Cortex','Differentiating','Proliferating','Hippocampus','Prefrontal']
keys=['NFE2L2','HMOX1','NQO1','GCLC','TXNRD1','SRXN1','SLC7A11','SOD2','TFAM','PPARGC1A','CYCS','BAX','BCL2','CASP9','CASP3']
x=g.pivot(index='gene',columns='model',values='logFC').reindex(index=keys,columns=models)
x.to_csv('selected.csv')
a=f.add_axes([.141,.225,.335,.64])
cm=LinearSegmentedColormap.from_list('signed',[blue,'white',red]);cm.set_bad('#dddddd')
im=a.imshow(x.values,vmin=-2,vmax=2,cmap=cm,aspect='auto')
for (i,j),v in np.ndenumerate(x.values):
 a.text(j,i,'–' if np.isnan(v) else f'{v:.2f}',ha='center',va='center',size=6.4,color='white' if abs(v)>1.32 else 'black')
a.set(yticks=range(len(keys)),yticklabels=[s.capitalize() for s in keys],xticks=range(5),xticklabels=['Cortex','Differentiating','Proliferating','Hippocampus','Prefrontal'])
a.tick_params(axis='x',labelrotation=40,length=0,labelsize=7)
for t in a.get_xticklabels():t.set_ha('right')
a.tick_params(axis='y',length=0)
a.axvline(2.5,color='black',lw=.7)
for yy in [6.5,10.5]:a.axhline(yy,color='black',lw=.45)
for i,l in [(1,'Quercetin'),(3.5,'Knockout')]:a.text(i,-.85,l,ha='center',va='bottom',weight='bold')
cb=f.colorbar(im,cax=f.add_axes([.16,.042,.29,.018]),orientation='horizontal',ticks=[-2,0,2]);txt(.224,.071,'log2 fold change',7)
a=f.add_axes([.71,.58,.255,.284])
for j,m in enumerate(models[1:]):
 for i in [0,1]:
  v=sm[(sm.model==m)&(sm['set']=='NRF2')&(sm.g==i)].y
  a.scatter(v,3-j+np.linspace(-.12,.12,len(v)),c=red if i else blue,s=15,edgecolor='white',lw=.3,label=['Reference','Exposed / KO'][i] if j==0 else None)
a.axvline(0,ls='--',lw=.55,c='.5');a.set(yticks=range(4),yticklabels=models[1:][::-1],ylim=(-.5,3.5),xlabel='Mean standardised expression')
a.legend(frameon=False,ncol=2,loc='lower right',bbox_to_anchor=(1.1,.98),fontsize=7,handletextpad=.2,columnspacing=1)
panel(.535,.451,'c','RNA changes across pathway members')
a=f.add_axes([.712,.138,.254,.227])
for i,k in enumerate(['Differentiating','Proliferating']):
 for j,n in enumerate(['NRF2','Respiration','Apoptosis']):
  v=g[(g.model==k)&g.gene.isin(read('modules').query('set==@n').gene)].logFC
  a.scatter(v,2-j+.17-i*.34+np.random.default_rng(j).uniform(-.11,.11,len(v)),s=4,color=[blue,red][i],alpha=.58,linewidths=0)
  a.plot([v.median()]*2,[2-j+.04-i*.34,2-j+.30-i*.34],lw=1.3,c='k')
a.axvline(0,ls='--',lw=.55,c='.45');a.set(yticks=range(3),yticklabels=['Apoptosis','Oxidative\nphosphorylation','NRF2 targets'],xlabel='log2 fold change',ylim=(-.46,2.46))
txt(.58,.05,'Differentiating',7.5,color=blue);txt(.795,.05,'Proliferating',7.5,color=red)
save('Mechanism-data')
