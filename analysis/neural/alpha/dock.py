from pathlib import Path
import numpy as np,subprocess as sp
from rdkit import Chem
from meeko import MoleculePreparation,PDBQTWriterLegacy
src=Path('3SQ6.pdb').read_text().splitlines()
Path('pentamer.pdb').write_text(''.join(l+'\n' for l in src if l.startswith('ATOM') and l[21] in 'ABCDE'))
sp.run(['mk_prepare_receptor.py','--read_pdb','pentamer.pdb','-o','pentamer','-p'],check=True)
def xyz(l):return [float(l[i:i+8]) for i in [30,38,46]]
for a,b in ['AB','BC']:
 lines=[l for l in src if l.startswith('HETATM') and 'EPJ '+a in l]
 m=Chem.MolFromPDBBlock('\n'.join(lines)+'\n',sanitize=False)
 idx={atom.GetPDBResidueInfo().GetName().strip():atom.GetIdx() for atom in m.GetAtoms()}
 m.GetAtomWithIdx(idx['N1']).SetFormalCharge(1)
 for aa,bb in [('C7','C8'),('C9','C10'),('N2','C11')]:
  m.GetBondBetweenAtoms(idx[aa],idx[bb]).SetBondType(Chem.BondType.DOUBLE)
 Chem.SanitizeMol(m)
 print(Chem.MolToSmiles(m),flush=True)
 m=Chem.AddHs(m,addCoords=True)
 st=MoleculePreparation().prepare(m)[0]
 lig,ok,err=PDBQTWriterLegacy.write_string(st)
 assert ok,err
 Path(a+'EPJ.pdbqt').write_text(lig)
 Path(a+'bound.pdbqt').write_text(Path('pentamer.pdbqt').read_text()+''.join(l+'\n' for l in lig.splitlines() if l.startswith(('ATOM','HETATM'))))
 pocket=np.mean([xyz(l) for l in lines],axis=0)
 rim=np.array([xyz(l) for l in src if l.startswith('ATOM') and l[17:26] in ['GLU '+a+' 185','ASP '+b+' 160'] and l[12:16].strip() in ['OE1','OE2','OD1','OD2']])
 assert len(rim)==4
 print(a,pocket,rim,flush=True)
 for typ,center,rec,ligand,size in [('control',pocket,'pentamer',a+'EPJ',20),('pocket',pocket,'pentamer','quercetin',20),('rim',rim.mean(0),a+'bound','quercetin',18)]:
  for seed in [123,456,789]:
   stem=f'{a}_{typ}_{seed}'
   cmd=f'vina --receptor {rec}.pdbqt --ligand {ligand}.pdbqt --cpu 3 --seed {seed} --exhaustiveness 12 --num_modes 9 --energy_range 8 --out {stem}.pdbqt'
   for k,v in zip('xyz',center):cmd+=f' --center_{k} {v} --size_{k} {size}'
   with open(stem+'.log','w') as f:sp.run(cmd.split(),stdout=f,check=True)
   print(stem,flush=True)
