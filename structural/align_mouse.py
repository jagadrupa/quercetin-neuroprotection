from Bio import PDB,Align,SeqIO
from Bio.SeqUtils import seq1
import numpy as np
h,f=[PDB.PDBParser(QUIET=True).get_structure(x,x+'.pdb')[0]['A'] for x in ['human','raw']]
def seq(c):return ''.join(seq1(r.resname) for r in c if r.id[0]==' ')
a=Align.PairwiseAligner(scoring='blastp').align(seq(h),seq(f))[0]
pairs=[(list(h)[i]['CA'],list(f)[j]['CA']) for i,j in a.indices.T if min(i,j)>=0]
s=PDB.Superimposer()
for cutoff in [4,3,2.5,None]:
 s.set_atoms(*zip(*pairs))
 print(len(pairs),s.rms)
 if cutoff:
  R,t=s.rotran
  pairs=[(x,y) for x,y in pairs if np.linalg.norm(x.coord-y.coord@R-t)<cutoff]
s.apply(list(f.get_atoms()))
for i,j in a.indices.T:
 if min(i,j)>=0 and list(h)[i].id[1] in [86,124,203,286,334,447,337,341]:print(list(h)[i],list(f)[j])
io=PDB.PDBIO()
io.set_structure(f)
io.save('mouse.pdb')
