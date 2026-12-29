"""Use raw coordinates for distances. Each frame remains in its original reference frame."""
from pathlib import Path
import numpy as np, csv
import openmm.app as app
from scipy.spatial.distance import cdist
with open('mouse_distances.csv','w') as f:
    out=csv.writer(f)
    out.writerow(['start','seed','ps','Trp86','His447','Tyr337'])
    for d,start in [('dynamics','A'),('alternative','B')]:
        top=app.AmberPrmtopFile(d+'/mouseall.parm7').topology
        ids=np.load(d+'/mousestart.npz')['ids']
        n=top.getNumAtoms()-32
        groups=[[a.index for a in top.atoms() if ids[a.residue.index]==r and a.element.symbol!='H'] for r in [86,447,337]]
        for seed in [11,22,33]:
            x=np.load(d+'/mouse'+str(seed)+'.npy')*10
            assert len(x)==201
            for i,y in enumerate(x):out.writerow([start,seed,i/20,*[round(cdist(y[g],y[n:n+22]).min(),5) for g in groups]])
