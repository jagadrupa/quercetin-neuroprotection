from run import *
import mdtraj as md, csv
def writer(name,heads):
 w=csv.writer(open(name+'.csv','w'));w.writerow(heads.split());return w
traj=writer('trace','target seed ps ligand_RMSD_A pocket_CA_RMSD_A mass_Rg_A SASA_A2 entrance_A hbonds contact_residues delta_MMGBSA_kcal_mol')
res=writer('residues','target seed residue CA_RMSF_A contact_fraction Hbond_fraction')
for t in ['fish','human','mouse']:
 info=np.load(t+'start.npz');ids=info['ids']
 systems=[setup(t,k) for k in ['all','rec','lig']]
 ctx=[mm.Context(s,mm.VerletIntegrator(.001),mm.Platform.getPlatformByName('CPU'),{'Threads':'1'}) for p,s in systems]
 top=md.Topology.from_openmm(systems[0][0].topology)
 atoms=list(top.atoms);n=len(atoms)-32
 masses=np.array([a.element.mass for a in atoms])
 ca=np.array([a.index for a in atoms if a.name=='CA'])
 li=np.arange(n,n+22)
 heav=np.array([a.index for a in atoms[:n] if a.element.symbol!='H'])
 residues=np.array([a.residue.index for a in atoms])
 width=[ca[list(ids).index(i)] for i in ([146,304] if t=='fish' else [124,286])]
 for seed in [11,22,33]:
  x=np.load(t+str(seed)+'.npy')
  assert len(x)==201 and np.isfinite(x).all()
  m=md.Trajectory(x.copy(),top,time=np.arange(len(x))*.05)
  sasa=md.shrake_rupley(m,n_sphere_points=240).sum(1)*100
  rg=md.compute_rg(m,masses=masses)*10
  for a in top.residues:a.resSeq=int(ids[a.index])
  m[0].save_pdb(t+str(seed)+'.pdb')
  m.save_dcd(t+str(seed)+'.dcd')
  m.superpose(m,0,atom_indices=ca)
  def rms(ix):return np.sqrt(np.mean(np.sum((m.xyz[:,ix]-m.xyz[0,ix])**2,axis=2),axis=1))*10
  lr,pr=rms(li),rms(ca)
  fluc=np.sqrt(np.mean(np.sum((m.xyz[1:,ca]-m.xyz[1:,ca].mean(0))**2,axis=2),axis=0))*10
  hb=md.baker_hubbard(m,freq=0,periodic=False,exclude_water=False)
  hb=hb[(hb[:,0]<n)!=(hb[:,2]<n)]
  ok=(md.compute_distances(m,hb[:,1:])<.25)&(md.compute_angles(m,hb)>np.deg2rad(120))
  hbr=residues[np.minimum(hb[:,0],hb[:,2])]
  contacts=[]
  for j,y in enumerate(x):
   con=set(residues[heav[cdist(y[heav],y[li]).min(1)<=.4]])
   contacts.append(con)
   es=[]
   for c,z in zip(ctx,[y,y[:n],y[n:]]):
    c.setPositions(z)
    es.append(c.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilocalories_per_mole))
   traj.writerow([t,seed,j*.05,lr[j],pr[j],rg[j],sasa[j],np.linalg.norm(y[width[0]]-y[width[1]])*10,ok[j].sum(),len(con),es[0]-es[1]-es[2]])
  for i,r in enumerate(list(top.residues)[:-1]):
   res.writerow([t,seed,r.name+str(ids[i]),fluc[i],np.mean([i in a for a in contacts[1:]]),ok[1:,hbr==i].any(1).mean()])
  print(t,seed,lr[-1],pr[-1],es)
