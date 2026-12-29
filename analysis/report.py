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
text(c,46,738,'Quercetin and the hippocampal expression',21,'t')
text(c,46,710,'signature of Alzheimer’s disease',21,'t')
y=676
abstract='The behavioural improvements reported in aluminium-exposed zebrafish raise a question about human disease. Do genes altered in Alzheimer’s disease (AD) move in the opposite direction after quercetin exposure? We selected 200 genes from two human hippocampal datasets and examined three human quercetin studies. In Werner syndrome mesenchymal stem cells (MSCs), 80 of 136 measured genes changed in the opposite direction. The exact one-sided P value was 0.167, the smallest possible with two samples per group. Neither monocytes nor aortic endothelial cells showed an overall reversal. Oxidative phosphorylation genes ranked lower in AD brain and higher in treated MSCs, but the treatment result was sensitive to the pathway model. No study tested quercetin in human AD brain tissue.'
Path('Abstract.txt').write_text(abstract+'\n');p(abstract,11.4,16)
fig('Graphical-abstract');end()
start(2,'From the zebrafish result to a human test')
p('Mani, Mittal and Katare reported better behavioural performance and changes in oxidative stress markers after quercetin treatment in an aluminium chloride model [1]. Mean brain acetylcholinesterase (AChE) activity was close to the control mean in treated fish. Catalase activity and malondialdehyde also moved towards control values.')
h('Table 1   Brain measurements from the published fish study')
table([207,75,112,125],[['Measure','Control','Aluminium','After quercetin'],['AChE (µmol/min/mg)','0.0066','0.0082','0.0068'],['Catalase (nmol/min/mg)','63.5','27.46','51.46'],['Glucose (mg/dL)','95.23','124.29','110.29'],['Malondialdehyde (nmol/mg)','0.964','1.57','0.99']])
p('Group means from the supplied transcription of [1]. The aluminium and treated groups were assessed three weeks apart. Individual observations were unavailable. No new significance tests were performed on these means.',9.6,13,'s')
h('Which changes recur in the human hippocampus?')
p('We compared 19 AD and 25 control hippocampal tissue samples with a second series of laser-captured hippocampal neurons from 10 AD and 13 control samples. Across 20,845 genes, the two sets of moderated t statistics correlated modestly (Spearman ρ = 0.24). Of these, 13,251 genes agreed in direction. We selected the 100 strongest increases and 100 strongest decreases by average t statistic among the agreeing genes, before matching them to each treatment dataset.')
p('The two series sample different aspects of disease. Whole tissue includes changes in cell proportions. Capturing neurons reduces that source of variation but selects neurons that survived until tissue collection. Neither comparison can identify which changes cause disease.')
h('Does the AChE hypothesis explain the expression result?')
p('ACHE RNA was lower in bulk hippocampus (log₂ difference −0.41, adjusted P = 0.036). Captured neurons gave a small positive estimate (+0.18, adjusted P = 0.85). ACHE therefore failed the agreement rule. Its lower expression in treated MSCs cannot be counted as reversal of a shared AD change.')
p('An enzyme can lose activity without a change in its RNA abundance. The structural supplement evaluates possible contacts with AChE. Neither the docking poses nor the RNA measurements establish direct inhibition in brain tissue.')
end()
start(3,'The direction of the response depends on the cells')
p('In the MSC experiment, both quercetin-treated samples scored below both vehicle controls. That is the strongest separation possible with four samples, but one of the six possible assignments must produce it. The two other studies showed positive scores. None of the three experiments had enough distinct assignments to yield an adjusted P value below 0.05 in this test.')
h('Table 2   Primary comparison with the shared hippocampal signature')
table([146,93,79,70,62,69],[['Study','AD up/down','Opposite','Score','P','BH q'],['Monocytes','100 / 100','85 / 200','+0.185','0.750','0.750'],['Aortic endothelium','67 / 98','75 / 165','+0.308','0.750','0.750'],['Werner MSCs','55 / 81','80 / 136','−0.504','0.167','0.500']])
p('AD up/down counts genes retained in the respective assay. A negative score indicates a shift opposite to AD. P values test the score, not the proportion of genes. Scores are standardised within experiments. Their magnitudes are not directly comparable across designs.',9.7,13,'s')
h('How much does gene selection matter?')
p('We repeated the analysis with 50 and 200 genes per direction. MSC scores remained negative (−0.561 and −0.402). Both other scores remained positive. Restricting the comparison to the same 130 genes in all three assays gave opposite-direction fractions of 58.5% in MSCs, 42.3% in monocytes and 46.2% in endothelial cells.')
p('As a preprocessing check, we repeated the disease models after quantile normalisation within each hippocampal dataset. The corresponding fractions were 59.7%, 41.5% and 45.2%. The MSC result was also weaker when the signature came from bulk hippocampus alone (score −0.031) than when it came from captured neurons alone (−0.554).')
h('What a negative score can mean')
p('The MSC samples came from a model of premature ageing. A proliferative or metabolic response to culture conditions could oppose an expression pattern in post-mortem tissue without restoring neuronal function. The monocyte study compared each volunteer with their own baseline without a concurrent placebo group. The endothelial study tested quercetin under oxidised LDL stress. None is a direct test in AD neurons.')
p('In Fig. 1 on the first page, grey hexagons show gene density and coloured points show the selected genes. The middle panel enumerates all possible label assignments, including the observed one. The black ticks on the bars mark 50%.',9.8,13,'s')
end()
start(4,'Brain regions, cell populations and pathways')
fig('Context')
p('Fig. 2   Disease signatures and pathway enrichment',10.5,13,'b')
p('a, Scores calculated separately from each AD comparison using up to 100 genes per direction. The middle five rows use pooled human entorhinal cortex nuclei. The last row compares 5xFAD and wild-type mouse hippocampal astrocytes. b, Selected competitive gene-set tests. Blue indicates lower ranks, red higher ranks. Dots indicate within-model FDR below 0.05. A cross marks fewer than five genes. Colour saturates at an absolute value of 3.',9.7,13,'s')
p('The MSC response opposed the human entorhinal neuron signature (−0.66) but aligned with the microglial signature (+0.33). The sign also differed between human entorhinal astrocytes (−0.23) and mouse hippocampal astrocytes (+0.23). These contrasts differ in brain region, disease model and sampling. None of the secondary tests reached nominal P < 0.05.')
p('Oxidative phosphorylation was the clearest disease-side finding. Genes in this set ranked lower in AD in both tissue and captured neurons in all three regions. In MSCs they ranked higher after treatment. The evidence for that second observation depended on how strongly the model assumed the genes were correlated.')
end()
start(5,'What the pathway comparison can support')
p('Four pathways ranked lower in both hippocampal AD comparisons and higher in treated MSCs at a within-model false discovery rate below 5%. We repeated the analysis with a larger assumed correlation among genes in each set. None of the four MSC results met the same threshold under that assumption.')
h('Table 3   Sensitivity of enrichment in quercetin-treated MSCs')
table([246,82,95,96],[['Pathway','Genes','q at 0.01','q at 0.05'],['MYC targets V1','196','<0.0001','0.104'],['mTORC1 signalling','190','0.0004','0.241'],['Unfolded protein response','109','0.0019','0.241'],['Oxidative phosphorylation','191','0.0269','0.633']])
p('Column headings give the assumed inter-gene correlation in CAMERA. Gene counts are those measured in MSCs. These four pathways were selected after inspecting the results. The complete tables accompany this report.',9.6,13,'s')
h('Why investigate oxidative phosphorylation?')
p('With the larger correlation assumption, the lower oxidative phosphorylation ranking in human hippocampus persisted in tissue (q = 0.00032) and neurons (q = 0.00147). The corresponding treatment signal was absent in monocytes and aortic endothelium. A follow-up experiment could test a specific prediction in neurons while measuring respiration directly.')
p('The fish study measured catalase activity and lipid peroxidation. Those measurements do not quantify mitochondrial respiration. The reactive oxygen species gene set ranked lower in both hippocampal comparisons, but its rank in MSCs did not show convincing opposition (q = 0.74).')
h('A discriminating follow-up')
p('Measure the hippocampal signature and oxygen consumption in AD donor-derived neurons and controls before and after exposure to quercetin or vehicle. Include a concentration range informed by measured free exposure. Assess viability and cell number so changes in survival can be separated from a shift in RNA abundance. Analyse independent donors as the biological replicates.')
p('A parallel AChE activity measurement would help distinguish an acute cholinergic effect from a slower transcriptional response. Evidence for either mechanism would still leave the question of protection against neuronal loss open.')
end()
start(6,'Cohorts and statistical methods')
p('All seven series were public before 1 January 2021. No SEA-AD samples were used. Dates refer to GEO release, not the version of the annotation files or software. Click an accession to open the series.',10.8,14.5)
for g,yr,desc in [('48350',2014,'Bulk tissue, age ≥60. Hippocampus 19 AD / 25 controls, entorhinal cortex 15 / 18, superior frontal gyrus 21 / 26. Models included age and sex.'),('5281',2006,'Laser-captured neurons. Same region order, 10 / 13, 10 / 13 and 23 / 11. Sex-adjusted models. Age sensitivity excluded entries with unclear units or zero age.'),('138852',2019,'Human entorhinal cortex. The released table contained six two-donor pools, three per group. We summed counts per pool and cell class. Five classes had ≥20 nuclei in every pool. We excluded endothelial, unidentified and doublet labels.'),('143758',2020,'Mouse hippocampal astrocytes. One 5xFAD and one wild-type sample at each of 4, 7, 10, 13 and 14 months. Model blocked by age. We retained one-to-one mouse–human MGI homology groups.'),('13899',2009,'CD14+ monocytes, three volunteers before and after 150 mg/day for two weeks. Samples paired by replicate number.'),('139288',2019,'Human aortic endothelial cells, oxidised LDL with or without 3 µM quercetin for 48 h. Three arrays per group.'),('116166',2018,'Werner syndrome mesenchymal stem cells. Two replicates per condition, 100 nM quercetin or vehicle from passages 5 to 7.')]:
 text(c,46,y,'GSE'+g,10,'b',blue);c.linkURL('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE'+g,(46,y-3,128,y+10));text(c,46,y-14,str(yr),9,'s',grey)
 for l in simpleSplit(desc,'s',10.3,427):
  text(c,138,y,l,10.3,'s');y-=13.4
 y-=12
h('Expression analysis')
p('We analysed each study separately. We log-transformed the deposited GPL570 intensities or ratios (base 2, floor 0.01), removed ambiguous multi-symbol probes and averaged probes by gene. The endothelial array used its deposited normalised values and mRNA probes. For counts we used edgeR expression filtering, TMM normalisation and limma–voom. Array models used limma with a mean–variance trend.',10.6,14.4)
p('Each regional comparison used one region at a time. Regions from the same cohort may share donors. We did not assume independence across regions or infer biological replication from the number of nuclei. Culture replicates may not represent distinct donors.',10.6,14.4)
end()
start(7,'Reversal tests and data sources')
h('Label permutations')
p('For unpaired experiments, we centred and scaled each gene across samples. For paired monocytes, we divided each within-person change by the root mean square of the three changes for that gene. Within each sample or pair we subtracted the average for AD-decreased genes from the average for AD-increased genes. The score is the treated minus control mean of this difference, or the mean paired difference in monocytes.')
p('The one-sided P value is the fraction of assignments giving a score no larger than observed. We enumerated all eight paired sign patterns, 20 endothelial allocations and six MSC allocations. Benjamini–Hochberg adjustment covered three primary tests. Secondary tests were adjusted separately by signature size. The percentage of opposite signs is descriptive. Genes were never permuted as independent replicates.')
h('Pathways and reproducibility')
p('Rank-based CAMERA pre-ranked tests compared each gene set with other genes using moderated t statistics. We used 50 Hallmark sets from Enrichr (MSigDB Hallmark 2020) and three exploratory panels for synapses, cholinergic signalling and amyloid biology. Sets required at least five genes. The default analysis fixed correlation at 0.01. We repeated the hippocampal and treatment analyses at 0.05. Pathway q values use Benjamini–Hochberg adjustment within each model.')
h('Selected publications and resources')
for name,url in [
('[1] Mani, Mittal & Katare (2018). Protective effects of quercetin in zebrafish.','https://doi.org/10.22377/ajp.v12i02.2412'),
('Quercetin supplementation and human monocyte expression (2010).','https://pubmed.ncbi.nlm.nih.gov/20416132/'),
('Quercetin in premature and physiological ageing (2018).','https://pubmed.ncbi.nlm.nih.gov/30069858/'),
('Quercetin and oxidised LDL-induced endothelial senescence (2020).','https://pubmed.ncbi.nlm.nih.gov/32410992/'),
('Grubman et al. Human entorhinal cortex single-nucleus atlas (2019).','https://pubmed.ncbi.nlm.nih.gov/31768052/'),
('Habib et al. Disease-associated astrocytes in ageing and AD models (2020).','https://pubmed.ncbi.nlm.nih.gov/32341542/'),
('MSigDB Hallmark gene sets, 2020 collection via Enrichr.','https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020')]:
 text(c,46,y,name,10.2,'s',blue);c.linkURL(url,(46,y-3,561,y+10));y-=19
p('The following structural supplement retains the earlier mouse, zebrafish and human docking and simulation results. Its figures and page numbers are local to that supplement.',9.8,13,'s')
end();c.save()
pages=PdfReader(buf).pages
for ix,page,op in figs:pages[ix].merge_transformed_page(page,op)
for name,n in [('Abstract',1),('Report',7)]:
 w=PdfWriter();w.add_metadata({'/Title':title})
 for page in pages[:n]:w.add_page(page)
 if n>1:
  w.append('Structural-supplement.pdf',outline_item='Structural supplement')
  w.add_outline_item('Expression analysis',0)
 w.write(name+'.pdf')
