from pathlib import Path
import csv
from rdkit import Chem
from meeko import PDBQTMolecule,RDKitMolCreate
import numpy as np
def atoms(t):
    return [s for s in Path(t+'.pdb').read_text().splitlines() if s.startswith('ATOM') and s[16] in ' A']
targets=['fish','human','mouse']
sites=list(csv.DictReader(open('reference_sites.csv')))
for row in sites:
    del row['ray']
    n=int(row['human'][3:])
    row['mouse']=next(s[17:20].title()+str(n) for s in atoms('mouse') if int(s[22:26])==n)
def save(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
save('sites',sites)
from rdkit.Chem import AllChem
from itertools import combinations
lig=dict(r.split() for r in open('ligands.tsv'))
ref=Chem.MolFromPDBBlock(''.join(l for l in open('4EY7.pdb') if l.startswith('HETATM') and l[17:22]=='E20 A'))
ref=AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(lig['donepezil']),ref)
out=[];contacts=[];summary=[]
for t in targets:
  protein=atoms(t)
  for name in ['quercetin']:
    best=[]
    for seed in [123,456,789]:
        p=Path(f'sensitivity/{t}_{name}_{seed}.pdbqt')
        raw=p.read_text()
        scores=[float(s.split()[3]) for s in raw.splitlines() if s.startswith('REMARK VINA RESULT')]
        mol=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(raw))[0])
        assert len(scores)==mol.GetNumConformers()
        assert mol.GetNumAtoms()==Chem.MolFromSmiles(lig[name]).GetNumAtoms()
        best.append(mol)
        with Chem.SDWriter(str(p.with_suffix('.sdf'))) as w:
            for i,score in enumerate(scores):
                mol.SetProp('score',str(score));w.write(mol,confId=i)
                xyz=mol.GetConformer(i).GetPositions()
                counts={'entrance':0,'deep':0,'other':0}
                for site in sites:
                    res=site[t]
                    aa=[s for s in protein if int(s[22:26])==int(res[3:])]
                    assert aa[0][17:20].title()==res[:3]
                    coords=np.array([[s[j:j+8] for j in [30,38,46]] for s in aa],float)
                    dist=np.linalg.norm(xyz[:,None]-coords,axis=2).min()
                    counts[site['group']]+=int(dist<=4)
                    if i==0:contacts.append(dict(compound=name,target=t,seed=seed,residue=res,group=site['group'],distance_A=round(dist,4),contact=int(dist<=4)))
                out.append(dict(batch='sensitivity',target=t,compound=name,seed=seed,rank=i+1,score=score,entrance_contacts=counts['entrance'],deep_contacts=counts['deep'],reference_RMSD_A=round(AllChem.CalcRMS(mol,ref,prbId=i),4) if t=='human' and name=='donepezil' else ''))
    rows=[r for r in out if r['target']==t and r['compound']==name and r['rank']==1]
    scores=[r['score'] for r in rows]
    rms=max(AllChem.CalcRMS(x,y) for x,y in combinations(best,2))
    summary.append(dict(target=t,compound=name,min=min(scores),median=np.median(scores),max=max(scores),max_pose_RMSD_A=round(rms,3),entrance_runs=sum(r['entrance_contacts']>0 for r in rows),deep_runs=sum(r['deep_contacts']>0 for r in rows)))
save('sensitivity/summary',summary)
save('sensitivity/modes',out);save('sensitivity/distances',contacts)
