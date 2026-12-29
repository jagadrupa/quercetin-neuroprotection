from layout import *
from io import BytesIO
from pypdf import PdfWriter,PdfReader,Transformation
buf=BytesIO();c=canvas.Canvas(buf,pagesize=(612,792));figs=[]
title='Quercetin and the hippocampal expression signature of Alzheimer’s disease'
def start(i,h):
 global y
 text(c,46,752,'Quercetin and Alzheimer’s disease',9,'s',grey);text(c,565,752,str(i),9,'s',grey,'right');line(c,46,742,565,742)
 text(c,46,704,h,18,'t');y=675
def p(s,size=11.3,dy=15.7,font='r'):
 global y
 for l in simpleSplit(s,font,size,519):
  text(c,46,y,l,size,font);y-=dy
 y-=9
def h(s):
 global y
 y-=5;text(c,46,y,s,12.5,'b');y-=22
def end():
 print(c.getPageNumber(),y);assert y>19;c.showPage()
def fig(file):
 global y
 page=PdfReader(file+'.pdf').pages[0];sc=525/float(page.mediabox.width);y-=sc*float(page.mediabox.height)
 figs.append((c.getPageNumber()-1,page,Transformation().scale(sc).translate(43,y)));y-=12
def table(widths,rows):
 global y
 line(c,46,y+13,565,y+13,ink)
 for i,row in enumerate(rows):
  x=46
  for j,(v,w) in enumerate(zip(row,widths)):
   f='b' if i==0 else 's'
   assert fm.stringWidth(v,f,10)<w-3,v
   text(c,x if not j else x+w-5,y,v,10,f,ink,'left' if not j else 'right');x+=w
  if i==0 or i==len(rows)-1:line(c,46,y-6,565,y-6)
  y-=21
 y-=5
start('1','Quercetin, cholinergic signalling and NRF2')
p('Could quercetin influence neuronal antioxidant defences through cholinergic signalling? We compared predicted binding poses across zebrafish, human and mouse acetylcholinesterase (AChE), modelled a second site on an α7 nicotinic receptor chimera and reanalysed a public screen of 218 compounds in mouse cortical cultures.')
fig('../../../figures/Graphical-abstract')
p('Graphical abstract   |   Dashed lines mark hypotheses. AChE scores summarise three searches per structure. The α7 distances refer to Glu185 and Asp160 with epibatidine retained. The RNA bars compare quercetin at eight hours with nine vehicles in GSE110256. The gene panel comes from published astrocyte experiments (PMID 28950908). The culture data do not identify which cells responded.',9.6,13,'s')
h('What the comparison shows')
p('Quercetin ranked first for the four-gene score. The score also tracked other NRF2 targets across compounds. With one sample per drug and no enzyme or channel activity measurements, these results cannot establish whether the response requires α7, bypasses AChE or protects neurons.',10.8,14.8)
p('Cross-species docking and simulations, pp. 2–8. Receptor docking and pathway tests, pp. 9–12. Earlier AChE, NRF2 and Alzheimer’s analyses, pp. 13–31, retain their original page labels.',9,12,'s')
end()
start('9','Where can quercetin fit on the α7 receptor?')
p('We first docked quercetin into the empty agonist site of the α7 extracellular domain. Because quercetin enhanced acetylcholine-evoked currents in a 2010 experiment [1], we also asked whether it could fit nearby while an agonist occupied the pocket. We retained the crystallographic agonist epibatidine and searched near Glu185 and Asp160, two residues implicated in calcium potentiation [2].')
fig('Docking')
p('Figure 1   |   Interface A–B, search seed 123. The projections use the same orientation and scale. Black lines show the two side chains. Grey shows the crystallographic ligand position after removal. Overlap in projection alone cannot establish atomic contact.',9.5,12.5,'s')
h('The two searches test different binding hypotheses')
p('With the pocket empty, each top quercetin pose overlapped the original agonist position. The closest heavy atoms were 0.56–0.74 Å apart on superposition. These poses are sterically incompatible with epibatidine in its crystal position. With epibatidine retained, the closest separation was 4.54–4.67 Å. The different search boxes and occupancy states prevent attributing the shift to occupancy alone.',10.8,14.8)
p('At the occupied B–C interface, quercetin approached an Asp160 oxygen within 3.2 Å. At A–B the distance exceeded 4.3 Å. Glu185 oxygens stayed more than 6 Å away at both interfaces. The top poses therefore give little support for simultaneous direct contact with both carboxylates. The model contains no calcium and cannot resolve calcium-dependent modulation.',10.8,14.8)
end()
start('10','Docking controls and structural limits')
h('Reproducing the crystallographic ligand position')
p('We used the 2.8 Å structure 3SQ6, released in 2011 [3]. The construct combines human α7 sequence with an acetylcholine-binding protein scaffold. It contains no transmembrane channel. Across all six redocking searches, the first-ranked epibatidine pose was 0.26–0.40 Å from the crystal pose. This checks the agonist pocket geometry. The proposed peripheral site lacks a comparable quercetin control.')
table([146,85,89,99,100],[['Search','Interface','Vina','Glu185 (Å)','Asp160 (Å)'],['Empty pocket','A–B','−7.66','5.80','2.86'],['Empty pocket','B–C','−8.17','6.08','4.23'],['Occupied periphery','A–B','−7.86','6.99','4.38'],['Occupied periphery','B–C','−7.57','6.52','3.17']])
p('Medians of first-ranked quercetin poses across three seeds per interface. Vina scores are in kcal/mol. Distances are the shortest separation from any ligand heavy atom to either carboxylate oxygen of the indicated residue. Scores cannot establish affinity, inhibition, agonism or potentiation.',9.6,12.7,'s')
h('Search design')
p('We prepared chains A–E with Meeko, removed waters, glycans and other non-protein atoms and used the same neutral quercetin input as the AChE study. We redocked protonated epibatidine from its crystal geometry. For the peripheral search we restored only the selected interface’s epibatidine at its original coordinates. The receptor and retained agonist were rigid.',10.7,14.6)
p('AutoDock Vina 1.2.7 used seeds 123, 456 and 789 at exhaustiveness 12. A 20 Å cube centred on epibatidine covered the agonist site. An 18 Å cube centred on the four carboxylate oxygens covered the periphery. We measured control RMSD in the receptor frame without fitting. The two interfaces are structural sensitivity checks within one crystal.',10.7,14.6)
p('Six of 53 peripheral poses came within 4 Å of both carboxylates, all below the top rank. We cannot exclude alternate poses. Docking frequencies are not occupancy probabilities.',10.4,14,'s')
end()
start('11','Does the response persist after accounting for Ache?')
p('In a 2017 study, the α7 agonist GTS-21 increased Hmox1, Txnrd1, Gclc and Osgin1 in inflammatory mouse astrocyte cultures. Nrf2 deletion prevented induction of these four genes. An α7 antagonist reduced induction of the first three [4]. We used the four reported genes as a panel and tested their response to quercetin in a separate 2018 cortical screen [5].')
table([168,116,117,118],[['Treatment','Four genes','After Ache','18 NRF2 targets'],['Quercetin','1','1','3'],['Pyridostigmine','68','141','108'],['Rivastigmine','113','98','103'],['Galantamine','114','130','149'],['Varenicline','210','200','212']])
p('Ranks among 218 treatments. Rank 1 indicates the largest score. The middle column ranks residuals after regressing the four-gene score on Ache RNA change. Varenicline can activate α7 in experimental systems and also acts at other nicotinic receptors [6]. Its activity in these cultures was not verified.',9.6,12.6,'s')
h('A large response with limited receptor specificity')
p('Quercetin ranked first after dropping each gene in turn, using median log2 change, or adjusting for Ache RNA, library prefix and seven neuronal markers. It remained first after also including the mean score of the other 15 NRF2 targets. These are comparisons of RNA levels. They cannot account for inhibition of the AChE protein.',10.7,14.7)
p('Across drugs, the four-gene score tracked the disjoint 15-gene score closely (Spearman ρ = 0.922). All four genes rose with 105 treatments. Among all 3,060 four-gene subsets of the original 18 NRF2 targets, quercetin ranked first for 689 (22.5%). The subsets overlap and this fraction is descriptive. A strong rank is compatible with a broad antioxidant response.',10.7,14.7)
p('The same 2017 group reported higher Hmox1 and Osgin1 in mouse brain with GTS-21 versus phosphate-buffered saline. Under inflammatory challenge, adding GTS-21 produced no significant difference for either gene [4]. Quercetin ranked first on this two-gene score in the cortical screen. Both genes also belong to the four-gene panel, so this is a sensitivity check.',10.7,14.7)
p('Chrna7 RNA rose by 0.37 log2 units with quercetin. Across drugs its correlation with the 18-gene score shifted from −0.27 to +0.09 after adjusting ranked values for Ache rank, prefix and the marker index. Receptor abundance, channel opening and cell survival were not measured.',10.7,14.7)
end()
start('12','What would establish an AChE-independent effect?')
p('The receptor hypothesis makes a specific prediction. If quercetin acts directly through α7, its effect on NRF2 should persist when AChE activity and agonist availability are held constant, and diminish when α7 signalling is removed. No eligible dataset we identified tested both conditions during quercetin exposure.')
h('What the experiments establish')
p('In frog oocytes expressing human α7, quercetin enhanced currents evoked by externally supplied acetylcholine [1]. This makes a receptor-level action plausible. The oocyte study did not measure NRF2. The astrocyte experiments tested a different compound under inflammatory stimulation [4]. The cortical screen measured RNA after eight hours, with one sample per treatment and nine vehicles [5]. The three systems answer different questions.',10.8,14.7)
p('In Alzheimer’s disease, the unresolved question is whether this route protects neurons during amyloid injury. The current data cannot distinguish α7 modulation from a separate redox response to quercetin or a combination of both. Neither receptor docking nor the four-gene score demonstrates neuroprotection.',10.8,14.7)
h('Expression analysis and data cutoff')
p('We reused the cortical TMM log counts and standardised each gene across 227 samples. Panel scores average those values and subtract the vehicle mean. Three of the four genes overlap the original 18 targets. We excluded those three when constructing the 15-gene comparison. Chrna7 used raw mouse counts with the same effective library sizes. The exploratory regressions use the marker index described in the AChE appendix.',10.4,14.2)
p('New analyses use structures, experiments and expression data available by 31 December 2020. The earlier precursor appendix separately identifies a dataset released in 2020 with a 2021 paper. It contributes no measurements to the new receptor comparison.',10.2,13.7)
h('Primary sources')
for lab,url in [('1   Quercetin and human α7 currents (2010)','https://pubmed.ncbi.nlm.nih.gov/20803082/'),('2   Mechanism of calcium potentiation of α7 (2020)','https://pmc.ncbi.nlm.nih.gov/articles/PMC7478872/'),('3   α7–AChBP chimera with epibatidine, PDB 3SQ6 (2011)','https://www.rcsb.org/structure/3SQ6'),('4   Astroglial α7 signalling, figures 5, 6 and 8 (2017)','https://pmc.ncbi.nlm.nih.gov/articles/PMC5615458/'),('5   Mouse cortical screen, GSE110256 (2018)','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110256'),('6   Varenicline at neuronal nicotinic receptors (2006)','https://pubmed.ncbi.nlm.nih.gov/16766716/')]:
 text(c,46,y,lab,9.7,'s',blue);c.linkURL(url,(46,y-2,550,y+10));y-=15
end();c.save()
pages=PdfReader(buf).pages
for ix,page,op in figs:pages[ix].merge_transformed_page(page,op)
old=PdfReader('../link/Report.pdf')
for file in ['Abstract','Report']:
 w=PdfWriter();w.add_metadata({'/Title':'Quercetin, cholinergic signalling and NRF2'})
 w.add_page(pages[0])
 if file=='Report':
  w.add_outline_item('Graphical abstract',0)
  def section(title,items):
   pos=len(w.pages)
   for page in items:w.add_page(page)
   w.add_outline_item(title,pos)
  section('Cross-species AChE docking and dynamics',old.pages[1:8])
  section('Alpha-7 docking and controls',pages[1:3])
  section('Pathway comparison and evidence limits',pages[3:])
  section('AChE inhibitor comparisons',old.pages[8:11])
  section('NRF2, mitochondria and apoptosis',old.pages[11:16])
  section('Neural signature reversal',old.pages[16:20])
  section('Human disease signatures and other comparisons',old.pages[20:])
 w.write(file+'.pdf')
