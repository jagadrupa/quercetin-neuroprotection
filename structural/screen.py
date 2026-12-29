from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation,PDBQTWriterLegacy
from pathlib import Path
import subprocess
for line in Path('ligands.tsv').read_text().splitlines():
    name,smi=line.split()
    mol=Chem.AddHs(Chem.MolFromSmiles(smi))
    assert AllChem.EmbedMolecule(mol,randomSeed=42)==0
    assert AllChem.MMFFOptimizeMolecule(mol,maxIters=2000)==0
    ligand,ok,msg=PDBQTWriterLegacy.write_string(MoleculePreparation().prepare(mol)[0])
    assert ok,msg
    Path(f'{name}.pdbqt').write_text(ligand)
    Path('poses').mkdir(exist_ok=True)
    for target in ['mouse','human','fish']:
        for seed in [123,456,789]:
            prefix=f'poses/{target}_{name}_{seed}'
            if Path(prefix+'.pdbqt').exists():continue
            cmd=f'vina --receptor {target}.pdbqt --ligand {name}.pdbqt --center_x -14.10846 --center_y -43.83271 --center_z 27.66993 --size_x 24 --size_y 24 --size_z 24 --exhaustiveness 2 --num_modes 6 --energy_range 10 --cpu 2 --seed {seed} --out {prefix}.pdbqt'
            with open(prefix+'.log','w') as log:subprocess.run(cmd.split(),stdout=log,check=True)