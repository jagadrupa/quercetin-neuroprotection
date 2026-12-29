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
start('M1','Quercetin and the neuronal response to injury')
p('Quercetin may prepare neurons for oxidative stress before injury occurs. In a mouse cortical screen, quercetin ranked third among 218 compounds for induction of NRF2 target genes. In separate rat experiments, protection depended on dose and injury model. The evidence is strongest for an early antioxidant response. Whether that response prevents mitochondrial damage and cell death in Alzheimer’s disease remains open.')
fig('Graphical-abstract')
p('Figure 1   |   From exposure to injury.   a, One exposed sample and nine vehicles at 8 h. b, Points and 95% confidence intervals from separate limma models, three samples per group. This precursor dataset was public in 2020 and published in 2021. c, Qualitative changes relative to amyloid alone. d, Changes relative to aluminium alone. Panels c and d summarise published observations. The arrows above connect findings from separate experiments.',9.6,13,'s')
end()
start('M2','What happens between exposure and cell death?')
h('An antioxidant response can outlast exposure')
p('In cultured neurons, quercetin pretreatment increased nuclear NRF2 and glutathione. The cells resisted a later hydrogen peroxide challenge even when intracellular quercetin and its metabolites were below detection [1]. That timing suggests that neurons changed their own defences. Direct scavenging by quercetin during the challenge alone would be difficult to reconcile with that result.')
p('NRF2 is a transcription factor. When it enters the nucleus it can increase production of enzymes that help a cell withstand oxidants. GCLC contributes to glutathione synthesis and NQO1 helps detoxify quinones. In the cortical screen, Gclc, Nqo1 and Hmox1 RNA increased by 0.62, 0.78 and 2.71 log2 units. Nfe2l2 RNA, which encodes NRF2, barely changed. RNA measurements cannot tell us where the protein was in the cell.')
h('Why mitochondria matter')
p('Oxidation can damage mitochondrial membranes. If cytochrome c escapes into the cytosol, it can help assemble the apoptosome, activating caspase-9 and then caspase-3. This pathway can commit a neuron to programmed cell death. Limiting early oxidative injury could therefore protect neurons without increasing respiratory gene expression.')
p('In aluminium-exposed rat hippocampus, quercetin reduced mitochondrial swelling and loss of cristae, the folds of the inner membrane. Less cytochrome c reached the cytosol. Bax fell, Bcl-2 rose and caspase-3 activation and DNA fragmentation declined [2]. These measurements link mitochondrial preservation to less apoptosis in a toxic injury model. They leave the role of NRF2 unresolved.')
h('The amyloid experiment sets a boundary on protection')
p('Ansari and colleagues pretreated rat neurons for one hour before a 24-hour challenge with 10 µM amyloid-β1–42 [3]. At 5 and 10 µM, quercetin reduced protein oxidation and lipid damage and improved both morphology and the MTT signal, a metabolic proxy for viability. At 20 and 40 µM the viability benefit disappeared. At 40 µM quercetin itself was toxic. These concentrations describe a culture experiment and cannot be translated into human doses.')
p('The amyloid study provides the closest link to Alzheimer’s pathology. It did not establish that NRF2 was necessary for rescue or that the same effect occurs in human disease.',10,14,'s')
end()
start('M3','Which responses track quercetin exposure?')
fig('Mechanism-data')
p('Figure 2   |   Mouse neural cultures and brain tissue.   a, Numbers show log2 differences from vehicle, untreated cells or wild type. Colour saturates at ±2. The last two columns compare untreated genotypes. b, Each dot represents a sample. Reference groups are untreated or wild type. c, Each dot represents one measured gene. Black lines show medians. The two precursor states come from the same study.',9.6,13,'s')
h('The knockout data limit the interpretation')
p('Nfe2l2 RNA fell sharply in knockout hippocampus and prefrontal cortex. The average target score fell slightly in hippocampus and rose slightly in prefrontal cortex (exact P = 0.40 and 0.60). Baseline tissue expression gave no consistent indication of NRF2 dependence. Neither study exposed the knockout mice to quercetin.',10.8,15)
p('The missing comparison is whether removing NRF2 diminishes the effect of quercetin on mitochondrial injury and neuronal survival under the same amyloid challenge.',10.8,15)
end()
start('M4','How specific is the antioxidant response?')
h('Cortical screen   /   one quercetin sample')
p('Quercetin ranked first for the reactive oxygen species response, third for NRF2 targets and 103rd for reversal of the human hippocampal Alzheimer’s signature. Higher expression of a stress response can reflect a stressor as well as an adaptive defence. The rankings describe the sample and cannot establish reproducibility or protection.')
table([205,100,107,107],[['Gene set','Cortex rank','Differentiating','Proliferating'],['NRF2 targets','3 / 218','14 / 16','15 / 17'],['Excluding three markers','4 / 218','11 / 13','12 / 14'],['Oxidative phosphorylation','162 / 218','83 / 170','81 / 172'],['Mitochondrial biogenesis','85 / 218','6 / 10','4 / 10'],['Apoptosis','136 / 218','71 / 110','66 / 112']])
p('The two right columns count genes with positive log2 changes among all measured members. Counts describe direction irrespective of statistical significance. Rank 1 indicates the largest increase.',9.5,13,'s')
h('Hippocampal precursors   /   sensitivity analysis')
p('Median NRF2 target changes were +1.23 and +0.88 log2 units in differentiating and proliferating cultures. Relative to other genes, these targets ranked unusually high (CAMERA adjusted P = 0.00021 and 0.00042). Increasing the assumed gene correlation from 0.01 to 0.05 and dropping Hmox1, Nqo1 and Gclc together gave adjusted P = 0.017 and 0.021.')
p('The sample-level evidence is weaker. With three samples per group, only 20 allocations are possible. Both target scores reached the smallest possible two-sided permutation P of 0.10. This test asks whether sample groups differ. The competitive test above asks whether target genes rank higher than the rest of the transcriptome.')
h('Mitochondrial and death pathways')
p('Median respiratory gene changes were −0.009 and −0.023 log2 units. Apoptosis genes tended to rise, including Bax. The upward enrichment weakened when assumed correlation increased (adjusted P from 0.008 to 0.129 and 0.049 to 0.288). Casp3 RNA cannot measure cleavage of caspase-3. These cultures provide no direct evidence of increased respiration or reduced apoptosis.')
end()
start('M5','Data, methods and sources')
h('Eligibility and comparisons')
p('All expression datasets were public before 1 January 2021. The main quercetin analysis uses the 2018 mouse cortical screen GSE110256. GSE150803 was released in May 2020 and its paper appeared in 2021. It serves only as a sensitivity analysis. The untreated knockout comparisons use GSE122422 (hippocampus, 2019) and GSE162315 (prefrontal cortex, released December 2020, included by release date). Each tissue has three wild-type and three knockout samples. No SEA-AD data were used.',10.7,14.8)
h('Expression and pathway estimates')
p('We retained one-to-one mouse–human orthologues. Cortical genes required at least one count per million in five of ten relevant samples. We used TMM-normalised log counts per million across the screen. For each gene we standardised expression across samples within a dataset, averaged those values within a set and subtracted the reference mean. We ranked all 218 treatments by decreasing score.',10.7,14.8)
p('For the knockout arrays we averaged probes by gene. We mapped GPL25454 coding probes by exact 60-base matching on either strand to mm10 RefSeq transcripts, retaining unique gene assignments. GPL29456 used annotated NM_ probes. For replicated arrays we fitted separate limma models with an empirical Bayes mean–variance trend. We enumerated all three-versus-three label permutations using absolute score differences.',10.7,14.8)
p('Mouse TRRUST v2 activation records without conflicting repression yielded 23 mapped NRF2 targets. Eight exploratory tests included the full and reduced panels, three Hallmark sets and curated biogenesis, pro-death and survival lists. CAMERA-PR used ranks of moderated t statistics. Benjamini–Hochberg correction was applied within each model and test setting. The archive contains all genes, memberships and results.',10.7,14.8)
h('Experimental evidence and data links')
for label,link in [('1   Neuronal glutathione and nuclear NRF2 (2010)     PMID 20554019','https://pubmed.ncbi.nlm.nih.gov/20554019/'),('2   Rat hippocampal mitochondria and apoptosis (2016)     PMID 26944603','https://pubmed.ncbi.nlm.nih.gov/26944603/'),('3   Ansari et al.   Amyloid challenge (2009)     PMID 18602817, results 3.1–3.5','https://pmc.ncbi.nlm.nih.gov/articles/PMC2737260/')]+[(i,'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+i) for i in ['GSE110256','GSE150803','GSE122422','GSE162315']]:
 text(c,46,y,label,9.5,'s',blue);c.linkURL(link,(46,y-2,550,y+10));y-=14
y-=8
p('The following appendices retain their own pagination and cover the human disease signature, neural and non-neural expression analyses, docking and simulations.',9.5,13,'s')
end();c.save()
pages=PdfReader(buf).pages
for ix,page,op in figs:pages[ix].merge_transformed_page(page,op)
for name,n in [('Abstract',1),('Report',5)]:
 w=PdfWriter();w.add_metadata({'/Title':'Quercetin, NRF2 and neuronal injury'})
 for page in pages[:n]:w.add_page(page)
 if n>1:
  for i,s in enumerate(['Graphical abstract','Mechanism and dose','Expression and knockout data','Pathway analysis','Methods and sources']):w.add_outline_item(s,i)
  w.append('../Report.pdf',outline_item='Disease signature and molecular modelling')
 w.write(name+'.pdf')
