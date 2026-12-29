import numpy as np, mdtraj as md,csv
from pathlib import Path
from scipy.spatial.distance import cdist
def read(f):return list(csv.DictReader(open(f+'.csv')))
for dr,n in [('poses',54),('sensitivity',9)]:
    rr=read('modes' if dr=='poses' else 'sensitivity/modes')
    assert len(list(Path(dr).glob('*.pdbqt')))==n
    for p in Path(dr).glob('*.pdbqt'):
        t,k,s=p.stem.split('_')
        assert [float(r['score']) for r in rr if (r['target'],r['compound'],r['seed'])==(t,k,s)]==[float(l.split()[3]) for l in p.read_text().splitlines() if l.startswith('REMARK VINA RESULT')]
for dr,n in [('dynamics',9),('alternative',3)]:
    assert len(list(Path(dr).glob('*.dcd')))==n
    for p in Path(dr).glob('*.dcd'):
        traj=md.load(str(p),top=str(p.with_suffix('.pdb')))
        x=np.load(p.with_suffix('.npy'))
        assert len(x)==201 and np.allclose(x,traj.xyz,atol=1e-5)
        t,s=p.stem[:-2],p.stem[-2:]
        if t=='mouse':
            rr=[r for r in read('mouse_distances') if r['seed']==s and r['start']==('A' if dr=='dynamics' else 'B')]
            for k in ['Trp86','His447','Tyr337']:
                ix=[a.index for a in traj.topology.atoms if a.residue.resSeq==int(k[3:]) and a.element.symbol!='H']
                z=np.array([cdist(y[ix],y[-32:-10]).min()*10 for y in traj.xyz])
                assert np.allclose(z,[float(r[k]) for r in rr],atol=2e-5)
                if k!='Tyr337':assert (z[1:]<=4).sum()==(200 if dr=='alternative' else 0)
        ca=traj.topology.select('name CA')
        traj.superpose(traj,0,atom_indices=ca)
        rms=np.sqrt(((traj.xyz[:,-32:-10]-traj.xyz[0,-32:-10])**2).sum(2).mean(1))*10
        assert np.allclose(rms,[float(r['ligand_RMSD_A']) for r in read(dr+'/trace') if r['target']==t and r['seed']==s],atol=.0001)
print('Verified 63 docking searches, 12 trajectories, ligand RMSD and mouse contacts.')
