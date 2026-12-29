import sys, numpy as np, subprocess
from pathlib import Path
from scipy.spatial.distance import cdist
from rdkit import Chem
import parmed as pm
t=sys.argv[1]
raw=[l for l in open('../'+t+'.pdb') if l.startswith('ATOM') and l[16] in ' A']
sg={int(l[22:26]):np.array(l[30:54].split(),float) for l in raw if ' SG ' in l}
ss=[(i,j) for i in sg for j in sg if i<j and np.linalg.norm(sg[i]-sg[j])<2.3]
res={}; last=0
with open('protein.pdb','w') as f:
 for l in raw:
  i=int(l[22:26])
  if last and i-last>1:f.write('TER\n')
  last=i
  res[i]=len(res)+1 if i not in res else res[i]
  if any(i in x for x in ss):l=l.replace('CYS','CYX')
  if i in ([495] if t=='fish' else [447]):l=l.replace('HIS','HID')
  f.write(l[:16]+' '+l[17:22].replace('HIS','HIE')+f'{res[i]:4}'+l[26:].replace('HIS','HIE'))
Path('leap.in').write_text('''source leaprc.protein.ff14SB
source leaprc.gaff2
set default PBRadii mbondi2
loadamberparams q.frcmod
q = loadmol2 q.mol2
p = loadpdb protein.pdb
'''+''.join(f'bond p.{res[i]}.SG p.{res[j]}.SG\n' for i,j in ss)+'''c = combine {p q}
saveamberparm c temp.parm7 temp.rst7
quit
''')
subprocess.run(['tleap','-f','leap.in'],stdout=open(t+'.out','w'),check=True)
s=pm.load_file('temp.parm7',xyz='temp.rst7')
m=Chem.AddHs(Chem.SDMolSupplier('../sensitivity/'+t+'_quercetin_123.sdf')[0],addCoords=True)
assert [a.atomic_number for a in s.atoms[-32:]]==[a.GetAtomicNum() for a in m.GetAtoms()]
x=s.coordinates;x[-32:]=m.GetConformer().GetPositions();s.coordinates=x
d=cdist(x,x[-32:-10]).min(1)
keep=set(a.residue.idx for a in s.atoms if d[a.idx]<7.5)
nums=list(res)+[999]
p=s[[a.residue.idx in keep for a in s.atoms]]
print(len(p.atoms),len(p.residues),ss)
for name,obj in [('all',p),('rec',p[:-32]),('lig',p[-32:])]:
 obj.save(t+name+'.parm7',overwrite=True)
np.savez(t+'start.npz',xyz=p.coordinates,ids=[nums[j] for j in sorted(keep)])
