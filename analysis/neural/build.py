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
text(c,46,738,'Quercetin in mouse neural cultures and the',21,'t')
text(c,46,710,'human Alzheimer’s expression signature',21,'t')
y=676
abstract='Does quercetin oppose the gene expression changes seen in Alzheimer’s disease (AD)? We compared two mouse neural culture datasets with a fixed signature from human hippocampal tissue and laser-captured neurons. In a 2018 cortical screen, quercetin ranked 103rd of 218 compounds for reversal. A single treated sample limits that comparison. In hippocampal precursors, the score was negative during proliferation and positive during differentiation. Neither result supported significant reversal. Expression of Hmox1, Nqo1 and Gclc increased in all three comparisons. The data suggest a more specific response to oxidative stress, although they cannot tell us whether the cells sustained less damage.'
Path('Abstract.txt').write_text(abstract+'\n');p(abstract,11.3,15.6)
fig('Graphical-abstract')
p('The cortical study was published in 2018. The precursor dataset was released in 2020 and its paper appeared in 2021. Panels c and d are therefore a separate analysis under the public-data cutoff.',9.5,12.5,'s')
end()
start(2,'The pre-2021 evidence from mouse cortex')
p('A 2018 study screened 218 compounds in primary mouse cortical cultures [1]. One sample received quercetin for eight hours. Nine received the vehicle, 0.2% DMSO. This provides a direct test of whether the direction of the response resembles the inverse of the human disease signature. It does not estimate variability among quercetin-treated cultures.')
h('Where did quercetin rank?')
p('We retained the previous selection of 100 AD-increased and 100 AD-decreased genes. Of the 141 genes mapped and expressed in the cortical comparison, 71 moved opposite to AD. The standardised score was +0.135. Negative values indicate reversal. Restricting the controls to the two vehicle samples with the same HI.3083 identifier prefix gave +0.668.')
p('For the across-drug ranking, we standardised gene expression over the full screen instead of the ten samples used above. Quercetin ranked near the middle for reversal but at the top for mean induction of a set of oxidative stress response genes. The latter comparison was exploratory.')
h('Table 1   Sensitivity of the cortical stress-response ranking')
table([335,78,106],[['Summary across genes','Genes','Rank of 218'],['Mean standardised expression','34','1'],['All detectable Hallmark members','40','1'],['Excluding Nqo1','33','1'],['Mean within-sample gene rank','34','3'],['Median standardised expression','34','29']])
p('Rank 1 denotes the highest response in this table. In Fig. 1a, rank 1 instead denotes the most negative AD score. Neither rank is a test of therapeutic efficacy.',9.6,12.8,'s')
h('How this relates to the zebrafish findings')
p('The zebrafish paper reported higher catalase activity and lower malondialdehyde in treated fish. An increase in stress-response transcripts is compatible with a protective response, but it can also follow increased stress. The cortical study did not test whether these changes preserved neurons, reduced lipid damage or improved cognition in an AD model.')
end()
start(3,'The 2020 hippocampal precursor dataset')
p('GSE150803 was public on 19 May 2020. Its peer-reviewed article appeared in 2021 [2]. We analysed its two culture conditions separately. Each had three untreated and three quercetin-treated samples. These cells came from the mouse hippocampal neural precursor system, not from an Alzheimer’s disease model.')
h('Table 2   Sensitivity to the size of the human AD signature')
table([156,80,83,83,60,57],[['Culture condition','Genes¹','Opposite','Score','P','BH q'],['Differentiating','50','23 / 65','+0.663','1.00',''],['Differentiating','100','52 / 122','+0.248','0.95','0.95'],['Differentiating','200','115 / 241','+0.133','0.80',''],['Proliferating','50','35 / 66','+0.241','1.00',''],['Proliferating','100','72 / 121','−0.187','0.15','0.30'],['Proliferating','200','129 / 234','−0.092','0.20','']])
p('¹ Genes selected per direction before matching orthologues. Opposite counts genes with a change opposite to AD among those measured. P values come from all 20 label assignments within each condition. Only the two primary tests at 100 genes per direction were adjusted together.',9.6,12.6,'s')
p('The negative score in proliferating cells changed sign with the smaller signature. In differentiating cells, a signature derived from bulk tissue alone gave −0.550 (nominal P = 0.05), but the neuron-only score was +0.499 (P = 1.00). The apparent reversal depends on which brain samples define the disease pattern.')
h('A more reproducible response within the precursor cultures')
p('Hmox1, Nqo1 and Gclc increased in both culture conditions. Hmox1 increased by 2.27 and 2.23 log2 units in differentiating and proliferating cells, respectively. The two human AD datasets disagreed on the direction of HMOX1. An increase in this transcript cannot be counted as reversal of a shared disease change.')
p('The earlier oxidative phosphorylation signal in non-neural stem cells did not recur here. Cell-cycle gene sets, including E2F targets and the G2/M checkpoint, ranked lower in both conditions even under the stronger gene correlation assumption. A change in proliferation or cell composition could account for some of the observed expression shifts.')
end()
start(4,'Methods, sources and scope')
p('The cutoff was 31 December 2020. A GEO search for quercetin retrieved 48 public series through that date. We found two suitable mouse neural culture datasets. We did not identify an eligible whole-brain or rat transcriptome with matched treatment and control data. We excluded SH-SY5Y series GSE6199 and GSE6200 because the administered compound was quercetin-3-glucoside. No SEA-AD data were used.')
h('Gene mapping and expression models')
p('We mapped mouse symbols or Entrez IDs to unique human orthologues using MGI. For GSE110256 we summed counts by symbol, retained genes with at least 1 count per million in five of the ten target and control samples, and computed TMM-normalised log2 counts per million across the screen. We report the single treated sample descriptively. Each drug was compared with the same nine controls.')
p('For GSE150803 we matched array IDs to GEO sample descriptions and used the deposited log2 quantile-normalised intensities. We required detection P < 0.05 in at least three of six arrays per condition. Keeping all mapped genes gave scores of +0.122 and −0.206. Limma models with an empirical Bayes mean–variance trend compared treated and control arrays separately within each condition. Replicate labels alone do not establish independent animals.')
h('Figure 1 and statistical tests')
p('a, Gene-wise standardisation across all 227 cortical samples preceded ranking by the change in mean AD-up minus mean AD-down expression. b, The 34 Hallmark reactive oxygen species genes shared by all three filtered datasets were averaged after standardisation. c, Within each condition we recomputed the AD score as the difference between treated and control means after scaling each gene across six arrays. P is the fraction of assignments at or below the observed score. d, Selected log2 fold changes with nominal 95% moderated confidence intervals. Symbols use human orthologue names.')
p('The reactive oxygen species pathway ranked higher in both conditions at an assumed inter-gene correlation of 0.01 (FDR 0.016 and 0.006). At 0.05 the respective FDRs rose to 0.36 and 0.17. These results warrant direct measurements of oxidative injury and survival in an AD-relevant neuronal system.',10.5,14.3)
for s,url in [('[1] Mouse cerebrocortical screen, 2018. GSE110256, sample GSM2983471.','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110256'),('[2] Mouse neural precursor cultures, released 2020. GSE150803.','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150803'),('Research articles     Human Molecular Genetics (2018)','https://pubmed.ncbi.nlm.nih.gov/29901742/'),('Stem Cell Reports (2021), Apple Peel and Flesh Contain Pro-neurogenic Compounds','https://pubmed.ncbi.nlm.nih.gov/33577796/')]:
 text(c,46,y,s,10,'s',blue);c.linkURL(url,(46,y-2,565,y+10));y-=16
p('The following appendices retain the original human signature derivation, non-neural comparisons and molecular modelling. Each appendix uses its own page numbers.',9.4,12,'s')
end();c.save()
pages=PdfReader(buf).pages
for ix,page,op in figs:pages[ix].merge_transformed_page(page,op)
for name,n in [('Abstract',1),('Report',4)]:
 w=PdfWriter();w.add_metadata({'/Title':'Quercetin in mouse neural cultures and the human AD signature'})
 for page in pages[:n]:w.add_page(page)
 if n>1:
  w.add_outline_item('Neural expression analysis',0)
  w.append('../Report.pdf',outline_item='Earlier expression and structural analyses')
 w.write(name+'.pdf')
