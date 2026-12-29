import openmm as mm,openmm.app as app,openmm.unit as u,numpy as np,time,sys
from scipy.spatial.distance import cdist
def setup(t,part):
 p=app.AmberPrmtopFile(t+part+'.parm7')
 raw=p._prmtop._raw_data
 n=p._prmtop.getNumTypes();types=set(p._prmtop._getAtomTypeIndexes())
 ids=np.array(raw['NONBONDED_PARM_INDEX'],int).reshape(n,n)
 
 for key in ['LENNARD_JONES_ACOEF','LENNARD_JONES_BCOEF']:
  a=raw[key]
  for i in range(n):
   if i+1 not in types:
    for j in ids[i]:a[j-1]='0'
 p._prmtop.getNonbondTerms()
 s=p.createSystem(nonbondedMethod=app.NoCutoff,implicitSolvent=app.OBC2,removeCMMotion=False)
 return p,s
if __name__=='__main__':
 for t in sys.argv[1:]:
  p,s=setup(t,'all')
  info=np.load(t+'start.npz');x=info['xyz']/10
  ids=info['ids']
  print(t,len(x),[type(f).__name__ for f in s.getForces()])
  near=cdist(x,x[-32:-10]).min(1)
  hold=mm.CustomExternalForce('0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)')
  for key in ['k','x0','y0','z0']:hold.addPerParticleParameter(key)
  for a in p.topology.atoms():
   if a.index>=len(x)-32 or a.element.symbol=='H':continue
   k=5000 if a.name in ('N','C','CA','O') or near[a.index]>0.6 else 0
   if k:hold.addParticle(a.index,[k,*x[a.index]])
  s.addForce(hold)
  for seed in [11,22,33]:
   start=time.time()
   integrator=mm.LangevinMiddleIntegrator(301,5,0.001)
   integrator.setRandomNumberSeed(seed)
   ctx=mm.Context(s,integrator,mm.Platform.getPlatformByName('CPU'),{'Threads':'1'})
   ctx.setPositions(x)
   if seed==11:
    mm.LocalEnergyMinimizer.minimize(ctx,10,300)
    x=ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(u.nanometer)
   ctx.setVelocitiesToTemperature(301,seed)
   frames=[x]
   for i in range(200):
    integrator.step(50)
    frames.append(ctx.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(u.nanometer))
    if i%10==9:
     print(seed,i+1,time.time()-start)
     np.save(t+str(seed)+'.npy',np.array(frames,dtype='f'))
   del ctx,integrator
