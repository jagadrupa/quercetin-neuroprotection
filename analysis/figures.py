import numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from pathlib import Path
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':8,'axes.titlesize':8.5,'axes.linewidth':.65,'axes.spines.right':False,'axes.spines.top':False,'xtick.major.width':.65,'ytick.major.width':.65,'xtick.major.size':3,'ytick.major.size':3,'pdf.fonttype':42,'svg.fonttype':'none'})
def load(n):return pd.read_csv('results/'+n+'.csv')
def save(f,n):
 for ext in ['pdf','png','svg']:f.savefig(n+'.'+ext,dpi=400)
def title(x,y,l,t):
 f.text(x,y,l,weight='bold',size=11);f.text(x+.035,y,t,size=9,weight='bold')
qs=['Monocyte','Endothelial','MSC'];labs=['CD14+ monocytes','Aortic endothelium','Werner syndrome MSCs']
r=load('reversal');z=load('null');h=load('hippocampus')
blue='#046599';red='#be4821';gray='#b3b9bd'
f=plt.figure(figsize=(7.25,5.5))
f.text(.018,.947,'Does quercetin reverse the Alzheimer’s hippocampal expression signature?',size=12,weight='bold')
f.text(.018,.903,'Human brain expression in Alzheimer’s disease (AD) compared with three independent quercetin studies outside the brain.',size=8)
title(.017,.825,'a','Hippocampal AD effects')
ax=f.add_axes([.09,.486,.325,.29])
ax.hexbin(h.bulk,h.neurons,gridsize=47,mincnt=1,bins='log',cmap='Greys',extent=(-14,14,-12,12),linewidths=.05,rasterized=False)
for arr,col in [(h[h.agree].nlargest(100,'mean_t'),red),(h[h.agree].nsmallest(100,'mean_t'),blue)]:
 ax.scatter(arr.bulk,arr.neurons,s=4,c=col,lw=0)
ax.axvline(0,c='.6',lw=.55);ax.axhline(0,c='.6',lw=.55)
ax.set(xlabel='Bulk tissue (moderated t)',ylabel='Captured neurons (moderated t)',xlim=(-14,14),ylim=(-12,12))
ax.text(-12,9,'ρ = 0.24')
f.text(.075,.362,'100 higher in AD',color=red);f.text(.253,.362,'100 lower in AD',color=blue)
title(.455,.825,'b','Quercetin response across the selected genes')
ax=f.add_axes([.678,.486,.233,.29])
for i,q in enumerate(qs):
 t=z[z.q==q].sort_values('score');j=2-i
 ax.scatter(t.score,j+np.linspace(-.16,.16,len(t)),s=14,c=gray,edgecolors='white',lw=.35)
 obs=t[t.observed].score.iloc[0];ax.scatter(obs,j-.16+.32*list(t.score).index(obs)/(len(t)-1),s=36,c=blue if obs<0 else red,zorder=4,edgecolors='black',lw=.5)
 ax.text(1.02,j,'P=%.3f'%r[(r.d=='Shared')&(r.q==q)&(r.n==100)].p.iloc[0],transform=ax.get_yaxis_transform(),va='center',ha='left',size=7)
ax.axvline(0,c='.4',ls='--',lw=.7);ax.set(yticks=[2,1,0],yticklabels=labs,ylim=(-.5,2.5),xlabel='Signature score',xlim=(-.6,.6))
ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False)
f.text(.48,.362,'Grey points show all label assignments. Colour marks the observed score.',size=7.5)
title(.017,.28,'c','Genes changing in the opposite direction to AD')
for i,q in enumerate(qs):
 p=r[(r.d=='Shared')&(r.q==q)&(r.n==100)].iloc[0]
 x=.023+i*.329;ax=f.add_axes([x,.134,.288,.059]);ax.barh(0,1,color='#e3e6e8');ax.barh(0,p.opposite,color=blue);ax.axvline(.5,lw=.8,c='k')
 ax.set_xlim(0,1);ax.axis('off');ax.set_title(labs[i],loc='left',pad=4)
 n=int(p.up+p.down)
 f.text(x,.096,f'{round(p.opposite*n)}/{n} genes ({p.opposite*100:.1f}%)     ',size=7.6)
f.text(.02,.027,'Only the stem-cell score was negative. No study showed statistically significant reversal.',size=8.8,weight='bold')
save(f,'Graphical-abstract')
f=plt.figure(figsize=(7.3,5.45))
title(.012,.955,'a','Reversal scores by disease signature')
title(.516,.955,'b','Pathway direction and evidence')
cm=LinearSegmentedColormap.from_list('div',[blue,'#ffffff',red])
def mat(ax,X,lim,lab,cols,fmt=True):
 im=ax.imshow(np.ma.masked_invalid(X),aspect='auto',vmin=-lim,vmax=lim,cmap=cm)
 for (i,j),v in np.ndenumerate(X):
  if fmt:ax.text(j,i,f'{v:.2f}',size=7,ha='center',va='center',color='white' if abs(v)>.59*lim else 'k')
  elif not np.isfinite(v) or abs(v)>-np.log10(.05):ax.text(j,i,'×' if not np.isfinite(v) else '•',ha='center',va='center',color='white' if abs(v)>2 and np.isfinite(v) else 'k')
 ax.set_xticks(range(len(cols)),cols,rotation=42,ha='right',rotation_mode='anchor');ax.set_yticks(range(len(lab)),lab)
 ax.tick_params(length=0,labelsize=7.3)
 for sp in ax.spines.values():sp.set_visible(False)
 return im
ds=['Bulk_hip','LCM_HIP','Bulk_ent','LCM_EC','Bulk_sup','LCM_SFG','astro','mg','neuron','oligo','OPC','Mouse']
names=['Hippocampus, tissue','Hippocampus, neurons','Entorhinal, tissue','Entorhinal, neurons','Frontal, tissue','Frontal, neurons','Astrocytes','Microglia','Neurons','Oligodendrocytes','Oligo. precursors','5xFAD astrocytes']
ax=f.add_axes([.196,.289,.247,.595])
mat(ax,r[r.n==100].pivot(index='d',columns='q',values='score').loc[ds,qs].values,1,names,['Monocytes','Endothelium','MSCs'])
for j in [5.5,10.5]:ax.axhline(j,lw=1,c='white')
f.text(.035,.076,'Negative scores indicate opposition to AD.',size=7.6,color=blue)
f.text(.035,.042,'Positive scores indicate concordance.',size=7.6,color=red)
p=load('pathways');p['signed']=-np.log10(p.FDR)*np.where(p.Direction=='Up',1,-1)
paths=['Oxidative Phosphorylation','Myc Targets V1','mTORC1 Signaling','Unfolded Protein Response','Reactive Oxygen Species Pathway','Inflammatory Response','Complement','Synaptic','Cholinergic','Amyloid']
x=p.pivot(index='path',columns='model',values='signed').loc[paths,['Bulk_hip','LCM_HIP']+qs]
im=mat(f.add_axes([.715,.289,.266,.595]),x.values,3,['Oxidative phosphorylation','MYC targets V1','mTORC1 signalling','Unfolded protein response','Reactive oxygen species','Inflammatory response','Complement','Synaptic','Cholinergic','Amyloid'],['Tissue','Neurons','Monocytes','Endothelium','MSCs'],False)
cb=f.colorbar(im,cax=f.add_axes([.604,.075,.34,.02]),orientation='horizontal',ticks=[-3,0,3])
cb.ax.tick_params(labelsize=7);cb.set_label('Signed −log10 (within-model FDR)',size=7.5,labelpad=1)
save(f,'Context')
