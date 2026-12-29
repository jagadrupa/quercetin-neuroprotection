from layout import *
from io import BytesIO
from pypdf import PdfReader,PdfWriter,Transformation
buf=BytesIO()
c=canvas.Canvas(buf,pagesize=(612,792))
title='Two predicted poses of quercetin in mouse acetylcholinesterase'
figs=[]
def para(y,s,size=11.2,dy=15.3,font='r',col=ink):
    for l in simpleSplit(s,font,size,518):
        text(c,47,y,l,size,font,col);y-=dy
    return y-7
def start(n,s):
    text(c,47,755,'Quercetin and acetylcholinesterase',9,'s',grey)
    text(c,565,755,str(n),9,'s',grey,'right')
    line(c,47,745,565,745)
    text(c,47,714,s,18,'t')
def end(y):
    print(round(y));assert y>19;c.showPage()
def figure(file,y,w=516):
    page=PdfReader(file+'.pdf').pages[0]
    sc=w/float(page.mediabox.width)
    b=y-sc*float(page.mediabox.height)
    figs.append((c.getPageNumber()-1,page,Transformation().scale(sc).translate((612-w)/2,b)))
    return b-12
def caption(y,h,s):
    text(c,47,y,h,10.4,'b');return para(y-15,s,9.6,12.6,'s')
def section(y,h,p):
    text(c,47,y-6,h,12.2,'b')
    return para(y-25,p,10.8,14.7)
text(c,47,739,'Two predicted poses of quercetin in',22,'t')
text(c,47,711,'mouse acetylcholinesterase',22,'t')
y=para(678,Path('Abstract.txt').read_text().strip(),11.4,15.8)
end(figure('Graphical-abstract',y-4))
start(2,'A second pose emerges in the mouse structure')
y=para(686,'The mouse and human enzymes have identical residues at all 16 positions we compared. Yet in the first screen, the closest approach to His447 was about 8 Å in mouse and 3 Å in human. Would the same contrast survive a more extensive search?')
y=figure('Fig1-poses',y)
y=caption(y,'Fig. 1 | Quercetin contacts depend on the search settings.','a, Top-ranked poses for seed 123 at exhaustiveness 2, projected in a common frame. Coloured bonds show quercetin, open circles mark oxygen and grey lines show the local protein. b, Minimum heavy-atom distances for all nine searches. Labels indicate contacts ≤4 Å before rounding. Columns use human numbering. c, Mouse distances at exhaustiveness 2 and 12. Circles, squares and triangles indicate seeds 123, 456 and 789. The dashed line marks 4 Å.')
y=para(y-5,'At exhaustiveness 12, two mouse searches placed quercetin within 3 Å of both Trp86 and His447. The third reproduced the initial orientation. The human result changed little. In zebrafish, all three searches now reached deeper residues, compared with two in the initial screen. A single top-ranked pose would have overstated the difference between mouse and human AChE.')
end(y)
start(3,'Metabolites differ in their contacts with mouse AChE')
y=para(686,'In mouse AChE, the median score for isorhamnetin differed from that of quercetin by less than 0.05 kcal/mol. That similarity obscures a difference in placement. One isorhamnetin pose reached both Trp86 and His447. None of the initial mouse quercetin poses did.')
y=figure('Fig2-screen',y-2)
y=caption(y,'Fig. 2 | Six ligands in three AChE structures.','a, First-ranked AutoDock Vina scores at exhaustiveness 2. Lines span three seeds. Symbols follow Fig. 1c and can overlap. b, Number of runs with a ligand heavy atom within 4 Å of each deeper residue. The labels follow each species’ sequence. The five positions are aligned across columns. Donepezil and galantamine are reference drugs.')
y=para(y-5,'Quercetin 3′-O-sulfate reached Trp86 and His447 in two mouse searches and missed both in the third. Quercetin 3-O-glucuronide contacted only Tyr337 among the five deeper positions in all three runs. The sulfate had a more negative median score than the glucuronide (−9.79 versus −8.56 kcal/mol). The scores alone cannot rank inhibitory potency.')
end(y)
start(4,'Local motion around the two mouse poses')
y=para(686,'The two mouse starting structures differed most clearly at Trp86 and His447. We followed the shortest distance from quercetin to each residue over 10 ps, with three initial velocity seeds per pose. The simulations began from separately minimised pockets.')
y=figure('Fig3-dynamics',y)
y=caption(y,'Fig. 3 | Restrained molecular dynamics of quercetin in local AChE fragments.','a, Heavy-atom root mean square displacement (RMSD) from the minimised quercetin pose after fitting pocket Cα atoms. b,c, Closest ligand–residue heavy-atom distances for mouse poses A and B. The dashed line marks 4 Å. Each trace comprises a starting frame and 200 saved frames at 0.05 ps intervals. All three panels use the same velocity seed colours.')
y=para(y-4,Path('motion.txt').read_text().strip())
end(y)
start(5,'Run-level measurements')
def tab(y,widths,rows):
    line(c,47,y+13,565,y+13,ink)
    for i,row in enumerate(rows):
        x=47
        for j,(v,w) in enumerate(zip(row,widths)):
            font='s' if i else 'b'
            assert fm.stringWidth(v,font,9.8)<w-3,v
            text(c,x if not j else x+w-4,y,v,9.8,font,ink,'left' if not j else 'right')
            x+=w
        if i==0 or i==len(rows)-1 or i%3==0:line(c,47,y-5,565,y-5)
        y-=18
    return y-4
text(c,47,682,'Table 1 | Median first-ranked Vina score (kcal/mol)',11,'b')
a=[['Ligand','Zebrafish','Human','Mouse']]
for k,l in zip(['quercetin','isorhamnetin','sulfate','glucuronide','donepezil','galantamine'],['Quercetin','Isorhamnetin','Quercetin 3′-O-sulfate','Quercetin 3-O-glucuronide','Donepezil','Galantamine']):
    d={r['target']:float(r['median']) for r in data('summary') if r['compound']==k}
    a.append([l]+[f'{d[t]:.3f}'.replace('-','−') for t in ['fish','human','mouse']])
y=tab(653,[209,103,103,103],a)
y=para(y,'Each median summarises three searches. In the human redocking control, the first-ranked donepezil pose differed from the 4EY7 crystal pose by 0.979, 0.970 and 0.978 Å for seeds 123, 456 and 789. This check applies to the human complex only.',10.2,13.5)
text(c,47,y-15,'Table 2 | Mean measurements during the 10 ps simulations',11,'b')
a=[['System','Seed','Ligand (Å)','Cα (Å)','H bonds','Contacts','SASA (Å²)']]
for dr in ['dynamics','alternative']:
    for r in data(dr+'/averages'):
        a.append([{'fish':'Zebrafish','human':'Human','mouse':'Mouse A' if dr=='dynamics' else 'Mouse B'}[r['target']],r['seed']]+[f'{float(r[key]):.3f}' for key in ['ligand_RMSD_A','CA_RMSD_A']]+[f'{float(r[key]):.2f}' for key in ['hbonds','contact_residues']]+[f"{float(r['SASA_A2']):.0f}"])
y=tab(y-44,[105,42,83,62,73,72,81],a)
y=para(y,'Ligand and Cα columns report RMSD after fitting. H bonds and contacts are the mean numbers of ligand–protein hydrogen bonds and contacting protein residues per frame. SASA is the solvent-accessible surface area of the entire simulated fragment including quercetin. Each mean excludes the minimised starting frame.',10,13.4,'s')
y=para(y-4,'The mouse pockets contain 34 and 50 protein residues for poses A and B, respectively. Their surface areas and energy estimates therefore describe different systems. Frame-level measurements are available in the accompanying CSV files.',10.6,14)
end(y)
start(6,'Methods and interpretation')
y=section(690,'Structures and alignment','The zebrafish homology model (Q9DDE3, template 6EUC.1.B) and mouse apo structure (1J06) were aligned to chain A of human AChE (4EY7), crystallised with donepezil. We fitted Cα pairs after sequence alignment and excluded outliers at 4, 3 and 2.5 Å. The final mouse fit retained 525 pairs (RMSD 0.56 Å). Of 16 selected positions, only zebrafish Phe94 differed from the mammalian residue, Tyr72. The comparison uses one conformation per species. A difference between structures need not be a species effect.')
y=section(y,'Ligand preparation and docking','RDKit generated one conformer per ligand (seed 42, MMFF minimisation). The models used neutral quercetin and isorhamnetin, monoanionic sulfate and glucuronide, and protonated reference drugs. Meeko 0.9.0 prepared the input files. The rigid receptors lacked waters and co-ligands. Incomplete mouse Lys496, outside the search box, was omitted during docking.')
y=para(y,'AutoDock Vina 1.2.7 searched a 24 Å cube centred at (−14.10846, −43.83271, 27.66993) Å. We used seeds 123, 456 and 789 with two CPU threads. The screen used exhaustiveness 2 and up to six poses. Nine additional quercetin searches used exhaustiveness 12 and up to nine poses. For each run we counted a contact if the shortest heavy-atom distance was ≤4 Å. RDKit compared donepezil with the crystal ligand using symmetry correction and no ligand refit.',10.8,14.7)
y=section(y,'Local molecular dynamics','The top pose from seed 123 at exhaustiveness 2 defined each primary pocket. The second mouse pocket used seed 123 at exhaustiveness 12. We kept whole residues within 7.5 Å of quercetin heavy atoms, including protein hydrogens in that selection. The excised chains had uncapped ends. Parameters were ff14SB for protein and the archived GAFF2 and AM1-BCC parameters for quercetin. The catalytic histidine carried its proton on Nδ.')
y=para(y,'OpenMM 8.6.1 used OBC2 implicit solvent, no nonbonded cutoff and up to 300 minimisation iterations. Harmonic restraints of 5,000 kJ/(mol·nm²) acted on backbone heavy atoms and protein heavy atoms beyond 6 Å. Each pocket underwent three 10 ps Langevin runs at 301 K, with friction 5/ps, 1 fs steps and seeds 11, 22 and 33. There was no separate equilibration. The trajectories are short, correlated samples of motion near the starting pose.',10.8,14.7)
y=section(y,'What remains unresolved','The wider search found more than one plausible geometry. Neither the search frequency nor these short simulations determines equilibrium occupancy. A concentration–response assay with mouse AChE could test inhibition directly. Interpreting the result in brain tissue would also require free concentrations of the parent compound and metabolites.')
end(y)
start(7,'Analysis details and sources')
y=section(690,'Relation to the zebrafish experiment','Mani and colleagues measured AChE activity in zebrafish and used an electric-ray structure for docking [1]. The present analysis asks whether a predicted interaction carries across the zebrafish model and two mammalian structures. The earlier electric-ray results are separate. The metabolites in this screen are candidate structures. The study supplies no mouse exposure measurements or mouse enzyme assays.')
y=section(y,'Trajectory measurements','MDTraj fitted the fragment Cα atoms to the minimised frame for RMSD and fluctuation calculations. Contact distances use unaligned coordinates. A hydrogen bond required an H–acceptor distance below 2.5 Å and a donor–H–acceptor angle above 120°. Each run contributed 200 post-minimisation frames. Contact frequencies are within-run descriptions. We did not treat frames or docking seeds as independent biological samples.')
y=para(y,'The analysis also reports mass-weighted radius of gyration, solvent-accessible area (Shrake–Rupley, 240 points per atom) and the Cα distance between Tyr124 and Trp286 or their zebrafish equivalents. The MM/GBSA column subtracts receptor and ligand energies from the complex energy at matching coordinates without restraint energies or entropy. The truncated systems and short sampling preclude binding free-energy estimates.',10.8,14.7)
text(c,47,y-7,'References and primary data',12.2,'b');y-=30
refs=[
('1   Mani RJ, Mittal K, Katare DP. Protective Effects of Quercetin in Zebrafish Model of Alzheimer’s Disease. Asian Journal of Pharmaceutics 12, S660–S666 (2018).',"https://www.researchgate.net/publication/327580543_Protective_Effects_of_Quercetin_in_Zebrafish_Model_of_Alzheimer's_Disease"),
('2   SWISS-MODEL Repository. Danio rerio acetylcholinesterase, UniProt Q9DDE3, template 6EUC.1.B.','https://swissmodel.expasy.org/repository/uniprot/Q9DDE3'),
('3   RCSB PDB. Human acetylcholinesterase in complex with donepezil. doi.org/10.2210/pdb4EY7/pdb','https://www.rcsb.org/structure/4EY7'),
('4   RCSB PDB. Crystal structure of mouse acetylcholinesterase in the apo form. doi.org/10.2210/pdb1J06/pdb','https://www.rcsb.org/structure/1J06'),
('5   Eberhardt J et al. AutoDock Vina 1.2.0. J Chem Inf Model 61, 3891–3898 (2021). doi.org/10.1021/acs.jcim.1c00203','https://doi.org/10.1021/acs.jcim.1c00203'),
('6   OpenMM and MDTraj. Simulation and trajectory analysis code, parameters, coordinates and frame-level data accompany this report.','https://openmm.org/')]
for v,url in refs:
    top=y+10;y=para(y,v,10,13,'s');c.linkURL(url,(47,y+8,565,top))
end(y)
c.save()
pages=PdfReader(buf).pages
for ix,page,op in figs:pages[ix].merge_transformed_page(page,op)
for name,n in [('Abstract',1),('Report',len(pages))]:
    w=PdfWriter();w.add_metadata({'/Title':title})
    for p in pages[:n]:w.add_page(p)
    w.write(name+'.pdf')
