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
start('1','Quercetin, acetylcholinesterase and NRF2')
p('Quercetin contacted the entrance to the acetylcholinesterase (AChE) gorge in all nine top-ranked poses across zebrafish, human and mouse structures. We then asked whether established cholinesterase inhibitors reproduced quercetin’s NRF2 target response in mouse cortical cultures. Quercetin ranked third on the primary score, ahead of all three inhibitors, but 66th by median RNA change. The screen cannot establish whether AChE inhibition caused this response.')
fig('Graphical-abstract')
p('a, Each point is one docking search. Vertical offsets separate seeds. b, Rank 1 denotes the highest score among 218 treatments. c,d, Each point represents a compound. Higher numeric ranks in these scatterplots indicate higher expression. Lines show linear fits before and after adjustment for library prefix and neuronal marker expression. The RNA screen used nine vehicle samples and one sample per drug.',9.3,12.3,'s')
p('Reading order   |   Cross-species docking and simulations, pp. 2–8. Tests of the AChE–NRF2 link, pp. 9–11. Pathway and Alzheimer’s signature analyses, pp. 12–27. Individual studies retain their own numbering.',9,12,'s')
end()
start('9','Do cholinesterase inhibitors mimic quercetin?')
p('If reducing AChE activity were enough to explain the large NRF2 target response, other inhibitors might produce a similar pattern under comparable conditions. We compared quercetin with three drugs from the same 2018 screen. Galantamine also served as a docking reference. The screen did not measure how much enzyme each treatment inhibited.')
fig('Specificity')
p('Figure 1   |   a, Log2 RNA changes relative to nine vehicles. Colours saturate at ±2. The six targets illustrate the response and were selected after examining the data. b, Distribution of correlations for 11,350 genes outside the 18-gene NRF2 score. The red line marks Ache.',9.3,12.4,'s')
h('The largest drop in Ache RNA occurred with pyridostigmine')
p('Pyridostigmine lowered Ache RNA by 1.02 log2 units relative to vehicle, compared with 0.45 for quercetin. Yet pyridostigmine ranked 108th for NRF2 target expression. Quercetin ranked third, with especially large changes in Hmox1, Srxn1 and Slc7a11. The largest fall in Ache RNA did not coincide with the largest target response.',10.7,14.6)
p('Quercetin ranked 103rd for reversing the human hippocampal Alzheimer’s signature. The pronounced antioxidant signal in this screen did not extend to broad reversal of disease-associated expression. No culture in this comparison received an amyloid challenge.',10.7,14.6)
end()
start('10','How specific is the association with Ache?')
p('Across 218 compounds, Ache RNA and the NRF2 score were inversely correlated (Spearman ρ = −0.628). Removing quercetin barely changed the result (−0.628). Among 11,350 genes outside the target set, 2,237 had correlations at least as negative as Ache. All seven neuronal markers examined had stronger inverse associations.')
h('Sensitivity to shared expression changes')
table([383,136],[['Adjustment to ranked values','Correlation'],['None','−0.628'],['Library prefix only','−0.510'],['Mean rank of seven neuronal markers only','−0.004'],['Library prefix and neuronal markers','+0.062'],['Library prefix and first transcriptome component','+0.313']])
p('We ranked expression and scores across compounds, regressed each rank vector on the listed covariates and correlated the residuals. The exploratory marker index averaged ranks for Map2, Nefl, Rbfox3, Snap25, Syn1, Syp and Tubb3. Omitting one marker at a time gave adjusted correlations from 0.0004 to 0.139. The first principal component used centred gene ranks excluding Ache, these markers and the NRF2 set.',10.6,14.4)
p('The association depends strongly on how we account for shared changes in neuronal RNA. These changes could themselves be drug effects. Adjustment may remove real biology, so the estimates cannot establish independence, mediation or a change in causal direction.',10.6,14.4)
h('Sensitivity to the pathway score')
table([190,94,118,117],[['Treatment','Primary','Same prefix','Median change'],['Quercetin','3 / 218','2 / 174','66 / 218'],['Rivastigmine','103 / 218','146 / 174','96 / 218'],['Pyridostigmine','108 / 218','96 / 174','76 / 218'],['Galantamine','149 / 218','87 / 174','135 / 218']])
p('The primary score averages standardised expression of 18 targets relative to vehicles. Quercetin ranked first to fourth when we omitted one gene at a time. Using the median log2 change instead gives less weight to large changes in a subset of genes and narrows the difference from pyridostigmine. The same-prefix comparison uses only treatments with a vehicle sharing the first seven characters of the library ID.',9.6,12.7,'s')
end()
start('11','Could acetylcholine signalling connect the two?')
h('One possible route runs through the α7 receptor')
p('AChE breaks down acetylcholine. If quercetin inhibits the enzyme in tissue that releases acetylcholine, the transmitter could remain available longer and stimulate α7 nicotinic receptors. A 2013 study found that an α7 agonist induced haem oxygenase-1 in hippocampal slices under ischaemic conditions. Removing Nrf2 abolished that induction. Microglia contributed to protection [1]. This supports a receptor-to-NRF2 link in that model.')
p('A second route could bypass AChE. In 2010, researchers found that quercetin enhanced acetylcholine-evoked currents through human α7 receptors expressed in frog oocytes [2]. That study measured receptor currents. It did not test whether they led to NRF2 activation. Separate neuronal experiments showed nuclear NRF2 and increased glutathione after quercetin exposure [3]. The experiments cannot be joined into a proven causal sequence.')
h('What the mouse data can resolve')
p('Raw Chrna7 reads were present in all 227 cortical libraries (331–1,212 reads). We checked the mouse counts directly because this receptor was absent from the filtered orthologue table. RNA cannot establish functional receptors, acetylcholine release or the cell type producing the response. The screen also lacks matched inhibitor potency, viability and NRF2 localisation measurements.',10.7,14.7)
p('In the reverse direction, Nrf2 deletion yielded small and uncertain Ache changes in hippocampus (+0.27 log2, 95% CI −0.23 to +0.77) and prefrontal cortex (+0.18, −0.07 to +0.42). Neither experiment included quercetin. The decisive missing comparison is whether the NRF2 response persists when AChE activity and α7 signalling are independently controlled during quercetin exposure.',10.7,14.7)
h('Sources and scope')
for lab,url in [('1   Microglial α7 receptors, NRF2 and HO-1 in ischaemia (2013)','https://pmc.ncbi.nlm.nih.gov/articles/PMC3785807/'),('2   Quercetin and human α7 receptor currents (2010)','https://pubmed.ncbi.nlm.nih.gov/20803082/'),('3   Quercetin, neuronal NRF2 and glutathione (2010)','https://pubmed.ncbi.nlm.nih.gov/20554019/'),('4   Mouse cortical expression screen, GSE110256 (2018)','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110256')]:
 text(c,46,y,lab,9.8,'s',blue);c.linkURL(url,(46,y-2,550,y+10));y-=15
y-=6
p('We used data released by 31 December 2020. The later precursor paper is identified separately in the pathway appendix. The new screen comparisons are descriptive. They do not measure neuronal rescue or clinical efficacy.',9.6,12.5,'s')
end();c.save()
pages=PdfReader(buf).pages
for ix,page,op in figs:pages[ix].merge_transformed_page(page,op)
old=PdfReader('../mechanism/Report.pdf')
for file in ['Abstract','Report']:
 w=PdfWriter();w.add_metadata({'/Title':'Quercetin, acetylcholinesterase and NRF2'})
 w.add_page(pages[0])
 if file=='Report':
  w.add_outline_item('Graphical abstract',0)
  def section(title,items):
   pos=len(w.pages)
   for page in items:w.add_page(page)
   w.add_outline_item(title,pos)
  section('Cross-species docking, metabolites and simulations',old.pages[16:23])
  section('Testing the AChE–NRF2 connection',pages[1:])
  section('NRF2, mitochondria and apoptosis',old.pages[:5])
  section('Neural signature reversal',old.pages[5:9])
  section('Human disease signatures and non-neural comparisons',old.pages[9:16])
  for i,cut in [(16,596),(20,626),(27,583)]:
   page=w.pages[i-1]
   from pypdf.generic import ContentStream
   stream=ContentStream(page.get_contents(),w)
   # Remove obsolete reading-order footnotes from previously paginated sections.
   keep=[];block=None
   for args,op in stream.operations:
    if op==b'BT':block=[]
    if block is None:keep.append((args,op));continue
    block.append((args,op))
    if op==b'ET':
     if not any(k==b'Tm' and float(a[-1])<792-cut for a,k in block):keep+=block
     block=None
   stream.operations=keep;page.replace_contents(stream)
 w.write(file+'.pdf')
