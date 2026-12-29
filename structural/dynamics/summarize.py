import numpy as np,csv
tr=list(csv.DictReader(open('trace.csv')))
res=list(csv.DictReader(open('residues.csv')))
assert len(tr)==1809
with open('averages.csv','w') as f:
 w=csv.writer(f)
 w.writerow(['target','seed','ligand_RMSD_A','CA_RMSD_A','Rg_A','SASA_A2','width_A','hbonds','contact_residues','MMGBSA_kcal_mol','mean_CA_RMSF_A'])
 for t in ['fish','human','mouse']:
  for seed in ['11','22','33']:
   rec=[list(r.values())[3:] for r in tr if r['target']==t and r['seed']==seed and float(r['ps'])>0]
   a=np.array(rec,float)
   assert np.isfinite(a).all()
   w.writerow([t,seed,*np.round(a.mean(0),3),round(np.mean([float(r['CA_RMSF_A']) for r in res if r['target']==t and r['seed']==seed]),3)])
  for k in sorted(set(r['residue'] for r in res if r['target']==t)):
   y=np.mean([[float(r['contact_fraction']),float(r['Hbond_fraction'])] for r in res if r['target']==t and r['residue']==k],0)
   if y[1]>.25:print(t,k,y)
