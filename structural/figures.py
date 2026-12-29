"""Regenerate figures from the deposited data. Run after contacts and dynamics analysis."""
from pathlib import Path
import csv, numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from scipy.spatial.distance import cdist
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':7.5,'axes.linewidth':.6,'axes.spines.right':False,'axes.spines.top':False,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':2.6,'ytick.major.size':2.6,'xtick.major.pad':3,'ytick.major.pad':3,'axes.labelpad':3,'axes.titlesize':8,'pdf.fonttype':42,'svg.fonttype':'none','lines.linewidth':.8})
def rows(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
T=['fish','human','mouse']; names=['Zebrafish','Human','Mouse']
C=['#007d72','#4264ad','#c54d25']; seeds=['123','456','789']
K=['quercetin','isorhamnetin','sulfate','glucuronide','donepezil','galantamine']
L=['Quercetin','Isorhamnetin','Quercetin 3′-O-sulfate','Quercetin 3-O-glucuronide','Donepezil','Galantamine']
M=rows('modes');S=rows('sites');D=rows('distances')
top={(r['target'],r['compound'],r['seed']):r for r in M if r['rank']=='1'}
def save(fig,name):
    for ext in ['pdf','svg','png']:fig.savefig(name+'.'+ext,dpi=420)
    plt.close(fig)
def tag(f,x,y,l):f.text(x,y,l,weight='bold',size=10.5,va='top')
def lab(f,x,y,l):f.text(x,y,l,weight='bold',size=8.2,va='top')
def species_key(f,x,y):
    for i,n in enumerate(names):
        f.text(x+i*.123,y,'●',color=C[i],size=8,va='center')
        f.text(x+i*.123+.019,y,n,va='center')
def ligand(t,s,folder='poses'):
    raw=Path(f'{folder}/{t}_quercetin_{s}.sdf').read_text().splitlines()
    n,m=map(int,raw[3].split()[:2])
    return np.array([l.split()[:3] for l in raw[4:4+n]],float),np.array([l.split()[:2] for l in raw[4+n:4+n+m]],int)-1,[l.split()[3] for l in raw[4:4+n]]
def unit(a):return a/np.linalg.norm(a)
mol=[ligand(t,'123') for t in T]
v=unit(mol[2][0].mean(0)-mol[1][0].mean(0))
a=unit(np.cross(v,[1,0,0]));b=np.cross(a,v)
def quality(u):
    return min(np.linalg.svd((x-x.mean(0))@np.stack([u,v]).T,compute_uv=False)[1] for x,_,_ in mol)
u=max([a*np.cos(w)+b*np.sin(w) for w in np.linspace(0,np.pi,180)],key=quality)
pr=np.stack([u,v]).T
xyz=np.vstack([m[0] for m in mol])
centre=((xyz@pr).max(0)+(xyz@pr).min(0))/2
def structure(ax,i):
    t=T[i];x,edges,e=mol[i]
    lines=[s for s in Path(t+'.pdb').read_text().splitlines() if s.startswith('ATOM') and s[16] in ' A']
    p=np.array([[s[j:j+8] for j in (30,38,46)] for s in lines],float)
    p=p[cdist(p,xyz).min(1)<5.5]
    bonds=np.transpose(np.where(np.triu(cdist(p,p)<1.86,1)))
    ax.add_collection(LineCollection((p@pr-centre)[bonds],color='#c9ccce',linewidths=.65,capstyle='round'))
    q=x@pr-centre
    for color,w in [('white',3.8),(C[i],2.0)]:
        ax.add_collection(LineCollection(q[edges],color=color,linewidths=w,capstyle='round'))
    ax.scatter(*q[np.array(e)=='O'].T,c='white',edgecolors=C[i],s=9,lw=.9,zorder=4)
    ax.set(xlim=(-11,11),ylim=(-11,11),aspect='equal');ax.axis('off')
    ax.plot([-10,-5],[-9,-9],color='black',lw=1.1);ax.text(-7.5,-8.3,'5 Å',ha='center',size=6.5)
def raster(ax,labels=True):
    vals={(r['target'],r['seed'],r['residue']):float(r['distance_A']) for r in D if r['compound']=='quercetin'}
    mat=np.array([[vals[t,s,r[t]] for r in S[:10]] for t in T for s in seeds])
    ax.imshow(np.where(mat<=4,mat,8),aspect='auto',cmap='Blues_r',vmin=2,vmax=8,interpolation='none')
    for (i,j),z in np.ndenumerate(mat):
        if z<=4:ax.text(j,i,f'{z:.1f}',ha='center',va='center',size=6.5,color='white' if z<4.1 else 'black')
    for y in [2.5,5.5]:ax.axhline(y,lw=1.4,color='white')
    ax.axvline(4.5,lw=1.4,color='white')
    ax.set(xticks=range(10),xticklabels=[s['human'] for s in S[:10]],yticks=range(9),yticklabels=seeds*3)
    for i,n in enumerate(names):ax.text(-1.43,i*3+1,n,ha='right',va='center',color=C[i],weight='bold',size=7)
    ax.tick_params(length=0,labelsize=6.5)
    for spine in ax.spines.values():spine.set_visible(False)
    for j,n in [(2,'Entrance'),(7,'Deep')]:
        ax.text(j,-1,n,va='bottom',ha='center',size=7.5)
        ax.plot([j-2.45,j+2.45],[-.75]*2,c='k',lw=.5,clip_on=False)
def scoreplot(ax,n=6):
    for i,t in enumerate(T):
        for j,k in enumerate(K[:n]):
            scores=[float(top[t,k,s]['score']) for s in seeds]
            y=j+(i-1)*.245
            ax.plot([min(scores),max(scores)],[y,y],c=C[i],lw=.85)
            for h,z in enumerate(scores):ax.scatter(z,y+(h-1)*.045,marker='os^'[h],s=10,color=C[i],edgecolor='white',lw=.28,zorder=3)
    ax.set(yticks=range(n),yticklabels=L[:n],ylim=(n-.55,-.55),xlabel='Vina score (kcal mol$^{-1}$)')
    ax.tick_params(axis='y',length=0)
    for j in range(n-1):ax.axhline(j+.5,color='.9',lw=.5,zorder=0)
    ax.spines['left'].set_visible(False)
def trace(ax,t,metric='ligand_RMSD_A'):
    for j,s in enumerate(['11','22','33']):
        a=np.array([[float(r['ps']),float(r[metric])] for r in tr if r['target']==t and r['seed']==s])
        ax.plot(*a.T,color=['#292929','#aa4279','#008ba6'][j],lw=.68)
    ax.set(xlim=(0,10),xticks=range(0,11,2),xlabel='Time (ps)')
def mdkey(f,x,y):
    for j,s in enumerate(['11','22','33']):
        f.text(x+.09*j,y,'—',color=['#292929','#aa4279','#008ba6'][j],size=9)
        f.text(x+.09*j+.024,y,'Seed '+s,size=7)
def binding():
    f=plt.figure(figsize=(7.1,5.2))
    tag(f,.012,.99,'a');lab(f,.055,.985,'Quercetin in the AChE gorge')
    for i,n in enumerate(names):
        ax=f.add_axes([.033+.329*i,.515,.293,.395]);structure(ax,i)
        ax.set_title(n+'  ('+['Q9DDE3','4EY7','1J06'][i]+')',pad=3,color=C[i],weight='bold')
    tag(f,.012,.47,'b');lab(f,.055,.464,'Distances to aligned residues (Å)')
    ax=f.add_axes([.132,.087,.497,.29]);raster(ax)
    tag(f,.657,.47,'c');lab(f,.7,.464,'Mouse AChE')
    ax=f.add_axes([.735,.087,.244,.29])
    for j,s in enumerate(seeds):
        for i,src in enumerate([D,sd]):
            z=[float(next(r['distance_A'] for r in src if r['target']=='mouse' and r['compound']=='quercetin' and r['seed']==s and r['residue']==res)) for res in ['Trp86','His447','Tyr337']]
            ax.scatter(np.arange(3)+(i-.5)*.32+(j-1)*.065,z,s=15,c=['#4c6287','#c45222'][i],marker='os^'[j],edgecolors='white',lw=.3)
    ax.axhline(4,ls='--',lw=.65,c='.45')
    ax.set(xticks=range(3),xticklabels=['Trp86','His447','Tyr337'],ylim=(2,10),ylabel='Closest distance (Å)',xlim=(-.48,2.48))
    for j,l in enumerate(['2','12']):ax.scatter([],[],color=['#4c6287','#c45222'][j],s=10,label=l)
    ax.legend(frameon=False,ncol=2,loc='upper right',handlelength=.6,columnspacing=.8,handletextpad=.4,fontsize=7)
    f.text(.735,.405,'Vina exhaustiveness',size=7)
    save(f,'Fig1-poses')
def screen():
    f=plt.figure(figsize=(7.1,4.9))
    tag(f,.012,.99,'a');lab(f,.05,.985,'Docking scores');species_key(f,.48,.97)
    ax=f.add_axes([.235,.515,.73,.395]);scoreplot(ax)
    tag(f,.012,.38,'b');lab(f,.05,.375,'Deep contacts in the top-ranked poses')
    for i,n in enumerate(names):
        ax=f.add_axes([.235+i*.254,.069,.22,.225])
        array=np.array([[sum(r['contact']=='1' for r in D if r['target']==T[i] and r['compound']==k and r['residue']==site[T[i]]) for site in S[5:10]] for k in K])
        ax.imshow(array,cmap=ListedColormap(['#f4f5f5','#c0d8e4','#699dc0','#154678']),vmin=0,vmax=3,aspect='auto')
        for (u,w),z in np.ndenumerate(array):
            ax.text(w,u,z,va='center',ha='center',color='white' if z==3 else 'black',size=7)
        ax.set(xticks=range(5),xticklabels=[site[T[i]] for site in S[5:10]],yticks=range(6),yticklabels=L if i==0 else ['']*6)
        ax.set_title(n,weight='bold',color=C[i],pad=4)
        ax.tick_params(length=0,axis='both');ax.tick_params(axis='x',labelsize=6.4)
        for sp in ax.spines.values():sp.set_visible(False)
    save(f,'Fig2-screen')
sd=rows('sensitivity/distances')
binding();screen()
def series(ax,start,metric):
    for j,s in enumerate(['11','22','33']):
        a=np.array([[float(r['ps']),float(r[metric])] for r in dist if r['start']==start and r['seed']==s])
        ax.plot(*a.T,c=['#292929','#aa4279','#008ba6'][j],lw=.65)
    ax.set(xlim=(0,10),xticks=range(0,11,2),xlabel='Time (ps)',ylim=(1.6,10.5),yticks=[2,4,6,8,10])
    ax.axhline(4,color='.45',ls='--',lw=.6)
def kinetics():
    f=plt.figure(figsize=(7.1,5.3))
    tag(f,.01,.99,'a');lab(f,.05,.985,'Quercetin displacement after fitting pocket Cα atoms')
    mdkey(f,.71,.963)
    ylim=np.ceil(max(float(r['ligand_RMSD_A']) for r in tr)*2)/2
    for i,(name,t) in enumerate(zip(['Zebrafish','Human','Mouse, pose A','Mouse, pose B'],T+['alt'])):
        ax=f.add_axes([.082+i*.236,.684,.194,.205])
        trace(ax,t);ax.set_title(name,pad=5)
        ax.set_ylim(0,ylim)
        if i==0:ax.set_ylabel('Ligand RMSD (Å)')
    tag(f,.01,.605,'b');lab(f,.05,.599,'Mouse AChE, pose A')
    tag(f,.01,.292,'c');lab(f,.05,.286,'Mouse AChE, pose B')
    for i,r in enumerate(['Trp86','His447','Tyr337']):
        for j,st in enumerate(['A','B']):
            ax=f.add_axes([.082+i*.316,.37-j*.278,.255,.157])
            series(ax,st,r)
            if i==0:ax.set_ylabel('Distance (Å)')
            if j==0:ax.set_title(r,pad=5)
    save(f,'Fig3-dynamics')
def abstract():
    f=plt.figure(figsize=(7.1,5.35))
    f.text(.018,.955,'How far does quercetin reach into the mouse acetylcholinesterase gorge?',size=11,weight='bold')
    f.text(.018,.915,'AutoDock Vina searches of zebrafish, human and mouse AChE with six ligands and three seeds per ligand',size=7.8)
    tag(f,.017,.88,'a');lab(f,.056,.875,'Quercetin in mouse AChE')
    global mol
    initial=mol[2]
    for i,st in enumerate(['A','B']):
        if i:mol[2]=ligand('mouse','123','sensitivity')
        ax=f.add_axes([.022+i*.201,.565,.196,.242])
        structure(ax,2)
        ax.set_title('Pose '+st,fontsize=7.5,pad=1)
    mol[2]=initial
    tag(f,.446,.88,'b');lab(f,.488,.875,'Mouse contacts by docking run')
    ax=f.add_axes([.524,.591,.448,.2])
    z=[]
    for src in [D,sd]:
        for s in seeds:
            z.append([float(next(r['distance_A'] for r in src if r['compound']=='quercetin' and r['target']=='mouse' and r['residue']==site['mouse'] and r['seed']==s)) for site in S[5:10]])
    z=np.array(z)
    ax.imshow(np.where(z<=4,1,0),aspect='auto',cmap=ListedColormap(['#eef0f1','#205373']),vmin=0,vmax=1)
    for (i,j),r in np.ndenumerate(z):ax.text(j,i,f'{r:.1f}',va='center',ha='center',size=7,color='white' if r<=4 else '#4d535a')
    ax.axhline(2.5,c='white',lw=2)
    ax.set(xticks=range(5),xticklabels=[r['mouse'] for r in S[5:10]],yticks=range(6),yticklabels=seeds*2)
    for j,vv in enumerate(['2','12']):ax.text(-1.32,1+j*3,vv,weight='bold',ha='center',va='center')
    for sp in ax.spines.values():sp.set_visible(False)
    ax.tick_params(length=0,labelsize=7)
    f.text(.446,.81,'Effort',size=6.8);f.text(.483,.81,'Seed',size=6.8);f.text(.584,.81,'Minimum distance (Å)     Blue ≤ 4 Å',size=7)
    f.text(.023,.52,'Only the more extensive search found pose B, which brought quercetin within 4 Å of both Trp86 and His447.',size=8.1)
    tag(f,.017,.466,'c');lab(f,.056,.46,'Quercetin and candidate metabolites')
    species_key(f,.176,.41)
    ax=f.add_axes([.224,.179,.312,.193]);scoreplot(ax,4);ax.tick_params(labelsize=7)
    tag(f,.57,.466,'d');lab(f,.61,.46,'Mouse His447 during local relaxation')
    ax=f.add_axes([.668,.179,.306,.217])
    for st,color in [('A','#c15222'),('B','#00587a')]:
        for seed in ['11','22','33']:
            a=np.array([[float(r['ps']),float(r['His447'])] for r in dist if r['start']==st and r['seed']==seed])
            ax.plot(*a.T,color=color,lw=.55)
    ax.set(xlim=(0,10),ylim=(1,11),xlabel='Time (ps)',ylabel='Distance (Å)',yticks=[2,4,6,8,10])
    ax.axhline(4,c='.5',ls='--',lw=.5)
    for i,col in enumerate(['#c15222','#00587a']):ax.text(.15+i*.47,1.05,'Pose '+'AB'[i],transform=ax.transAxes,color=col,size=7.2,weight='bold')
    f.text(.02,.048,'Three restrained 10 ps simulations per pose tracked local motion in mouse AChE fragments. The dashed line marks 4 Å.',size=7.5)
    save(f,'Graphical-abstract')
tr=rows('dynamics/trace')+[dict(r,target='alt') for r in rows('alternative/trace')]
dist=rows('mouse_distances')
kinetics();abstract()
