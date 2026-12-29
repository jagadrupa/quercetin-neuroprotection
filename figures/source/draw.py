from reportlab.graphics.shapes import Drawing, Group, Circle, Ellipse, String, Rect, Line, Polygon
from reportlab.graphics.svgpath import SvgPath
from reportlab.graphics import renderPDF,renderSVG
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
import json,csv,math,numpy as np,os
from pathlib import Path
os.chdir(Path(__file__).parent)
for k,n in zip(['Arial','Arial-Bold','Arial-Italic'],['Arial','Arial Bold','Arial Italic']):
 fm.registerFont(TTFont(k,'/System/Library/Fonts/Supplemental/'+n+'.ttf'))
W,H=1500,798
d=Drawing(W,H);root=Group();root.translate(0,H);root.scale(1,-1);d.add(root);root.translate(320,0);g=root
ink='#142f42';blue='#306390';teal='#137d79';red='#c54b31';sub='#405e70';white='#ffffff';light='#eef6fb';gold='#f5b337'
def col(s):return HexColor(s) if s else None
def add(item):g.add(item)
def style(f,s,w):return dict(fillColor=col(f),strokeColor=col(s),strokeWidth=w)
def path(v,f=None,s=None,w=2):add(SvgPath(v,strokeLineCap=1,strokeLineJoin=1,**style(f,s,w)))
def ell(x,y,rx,ry,f,s=None,w=1.5):add(Ellipse(x,y,rx,ry,**style(f,s,w)))
def dot(x,y,r,f,s=None,w=1.5):add(Circle(x,y,r,**style(f,s,w)))
def line(x,y,u,v,c=ink,w=2):add(Line(x,y,u,v,strokeColor=col(c),strokeWidth=w,strokeLineCap=1))
def txt(x,y,s,z=21,c=ink,b=0,anchor='middle'):
 font=['Arial','Arial-Bold','Arial-Italic'][b]
 q=Group();q.translate(x,y);q.scale(1,-1);q.add(String(0,0,s,fontName=font,fontSize=z,textAnchor=anchor,fillColor=col(c)));add(q)
def group(x,y,s=1):
 global g
 g=Group();g.translate(x,y);g.scale(s,s);root.add(g)
def reset():
 global g
 g=root
def arrow(x,y,u,v,c=sub,w=3):
 a=math.atan2(v-y,u-x);dx,dy=math.cos(a),math.sin(a)
 line(x,y,u-10*dx,v-10*dy,c,w)
 add(Polygon([u,v,u-15*dx+7*dy,v-15*dy-7*dx,u-15*dx-7*dy,v-15*dy+7*dx],**style(c,None,0)))
def mol(x,y):
 p,atoms,bonds=json.load(open('mol.json'));p=np.array(p)*21;p[:,0]*=-1;p+=[x-17,y]
 for i,j,k in bonds:
  u,v=p[i],p[j];e=(v-u)/np.linalg.norm(v-u);h=np.array([-e[1],e[0]])
  for t in ([-2,2] if k==2 else [0]):
   line(*(u+h*t),*(v+h*t),ink,2.4)
 for ring in [[5,6,7,8,10,12],[14,15,16,18,19,21]]:
  dot(*p[ring].mean(0),16,None,ink,2)
 line(*(p[2]+[-6,-3]),*(p[4]+[-3,6]),ink,2)
 for i,(u,v) in enumerate(p):
  if atoms[i]=='O':
   dot(u,v,10,white)
   txt(u+(0 if i in (0,13) else 7 if u>x else -7),v+6,'O' if i in (0,13) else 'OH' if u>x else 'HO',18,red,1)
ink='#20313d';sub='#526573';vio='#69508d';hyp='#344a63';teal='#146d6a';amber='#a34b1b'
def dashed(p,finish=None,color=hyp):
 a=SvgPath(p,strokeColor=col(color),fillColor=None,strokeWidth=2.7,strokeLineCap=1,strokeDashArray=[6,7]);add(a)
 if finish:arrow(*finish,color,2.7)
def ach(x,y,r=6):
 dot(x,y,r,'#efb742','#ad701a',1.2)
 dot(x-r*.24,y-r*.3,r*.29,'#ffdc87')
def ves(x,y,r):
 dot(x,y,r,'#fefbfa','#6b94b4',2.3);dot(x,y,r-4,None,'#acd1e5',1.7)
 for u,v in [(-.49,-.15),(.09,-.48),(.45,.1),(-.25,.4)]:ach(x+u*r,y+v*r,r*.16)
add(Rect(0,0,W,H,**style(white,None,0)))
def curve(d,c,w=2):path(d,None,c,w)
# Axon terminal and vesicle fusion
term='M840 -4 C829 35 733 13 701 80 C673 141 735 174 803 174 L836 174 C853 172 844 154 837 144 C813 109 879 88 893 124 C906 152 866 168 895 174 L1040 174 Q1147 174 1188 104'
path(term+' L1188 -5Z','#e0eff9')
for dy,c,w in [(-6,'#94bbd5',3),(0,'#557b99',2)]:
 group(0,dy);curve(term,c,w);reset()
for a in [(753,115,27),(810,72,28),(917,55,32),(966,125,26),(1046,98,35),(1126,65,23)]: ves(*a)
for a in [(854,130),(879,124),(869,145),(862,170),(874,195),(829,207),(795,198),(776,232),(736,219),(702,242),(666,211),(646,254),(588,220),(566,214),(493,241),(441,224),(397,249),(338,253),(296,277)]:ach(*a,7)
txt(917,222,'ACh',23,amber,1,'start')
curve('M899 226 Q870 228 844 213','#8b6837',1.6)
# Membrane
def height(x):return 363+12*np.cos(x/132)-8*np.sin(x/80)
path('M0 737 L0 375 '+' '.join('L%.2f %.2f'%(x,height(x)) for x in range(0,1181,4))+' L1180 737Z','#fff3ed')
for x in range(7,1180,14):
 y=height(x)
 for j in (-1,1):
  for k in (-3,3):curve('M%.1f %.1f l-1 %s l2 %s'%(x+k,y+j*16,-7*j,-8*j),'#d69882',1.55)
  dot(x,y+j*18,5.8,'#f2c3ae','#cb846d',1.15)
# Inhibitory branch
group(205,106,.88);mol(0,0);reset()
txt(205,207,'Quercetin',29,ink,1)
dashed('M205 221 L205 260');line(186,262,224,262,hyp,4)
group(201,307,.83)
path('M-66 10 C-77 -9 -52 -39 -32 -35 C-8 -49 17 -35 25 -24 C29 -17 10 -12 16 -2 C23 8 33 -4 40 -11 Q48 -17 60 -4 C83 29 42 48 17 37 C-11 54 -43 38 -45 26 Q-60 26 -66 10Z','#76bdae','#296f6a',2.5)
path('M-64 8 Q-55 22 -38 17 Q-25 38 9 29 Q35 17 55 29 C44 41 24 39 17 37 C-11 54 -43 38 -45 26 Q-60 26 -64 8Z','#48a596')
curve('M-51 -13 Q-37 -30 -21 -25 Q-6 -34 9 -24','#b2e1d6',5)
curve('M12 -21 C-13 1 13 20 35 6','#408d83',3)
reset()
txt(122,314,'AChE',24,teal,1,'end')
dashed('M270 293 Q379 307 485 270',(479,272,497,266))
txt(376,322,'↑ ACh',24,amber,1)
# receptor
dashed('M341 105 C460 105 500 141 529 206',(525,197,536,222))
txt(493,94,'Modulation',21,hyp)
for side in (-1,1):
 group(585,height(585));g.scale(side,1)
 path('M33 -15 Q58 -32 70 -73 Q81 -106 54 -118 Q20 -132 24 -96 L11 -41 L12 30 Q23 49 39 32Z','#9385c3','#55497e',2.4)
 path('M30 -29 C61 -60 31 -77 61 -91 Q78 -92 76 -73 Q70 -29 47 -17 L49 32 Q47 43 35 38Z','#b8ace1','#605387',2)
 path('M10 -25 C26 -56 -4 -93 20 -106 Q38 -116 49 -100 Q61 -78 38 -52 Q27 -39 30 -19 L30 35 C30 51 11 51 11 36Z','#b4a8db','#574987',2.3)
 curve('M21 -73 Q14 -102 32 -100','#dfd8f2',5)
 for k,c in [(17,'#7966ad'),(29,'#9281c3'),(43,'#8371ba')]:curve('M%d -23 L%d 34'%(k,k),c,8)
 reset()
ach(539,267,7);ach(631,267,7)
txt(689,311,'α7 nAChR',25,'#55497e',1,'start')
curve('M662 316 L679 305','#55497e',1.6)
for x,y in [(581,258),(594,282),(584,314),(585,353),(584,394),(568,420),(601,441),(539,443)]:
 dot(x,y,6.2,'#669dce','#3a659d',1.2)
arrow(614,404,614,437,blue,2.7)
txt(650,430,'Ca',24,blue,1);txt(675,419,'2+',15,blue,1)
# Nuclear transcription
ell(270,580,222,125,'#c0d8ea','#688da9',2)
ell(270,580,213,116,'#e5f1fb','#86abc6',2)
for a in [.08,.9,1.62,2.42,3.38,4.05,4.92,5.62]:
 x=270+217*math.cos(a);y=580+121*math.sin(a)
 dot(x,y,7.5,'#91b4ce','#6287a5');dot(x,y,3.2,'#fff3ed')
txt(177,518,'Nucleus',20,'#526e84')
dashed('M524 453 C455 463 425 462 330 521',(340,515,321,528))
# DNA double helix
for x in range(110,432,7):
 y=17*np.sin((x-110)/16)
 line(x,595-y,x,595+y,'#849bb9',2.7)
for k,c in [(1,'#547dad'),(-1,'#304e80')]:
 curve('M110 595 '+' '.join('L%d %.2f'%(x,595+k*17*np.sin((x-110)/16)) for x in range(111,433)),c,5.7)
path('M207 560 C208 534 241 523 261 537 Q277 519 298 530 C326 529 343 551 332 576 Q329 593 304 590 Q276 608 261 586 C228 599 207 586 207 560Z','#489b92','#23675e',2)
txt(270,569,'NRF2',25,white,1)
txt(270,654,'Antioxidant genes',23,ink,1)
# gene response to protection
dashed('M383 559 C456 518 526 529 570 549',(559,544,580,553))
for k in range(3):
 x=593+10*k;y=535+20*k
 curve(f'M{x} {y} c16 -26 33 23 53 0 c18 -23 31 20 51 -1','#378981',3.6)
 for i in range(6):line(x+9+16*i,y+[-6,1,8,0,-6,3][i],x+11+16*i,y+[-12,-5,2,-6,-12,-3][i],teal,1.5)
txt(654,624,'↑ Antioxidant',23,teal,1)
txt(654,652,'defence',23,teal,1)
dashed('M738 552 Q772 551 814 551',(803,551,824,551))
# mitochondrial cristae
group(979,555,1.09)
g.rotate(-13)
path('M-115 -10 C-109 -52 -56 -67 -3 -49 C40 -36 87 -78 111 -31 C141 23 68 70 1 54 C-51 42 -125 65 -115 -10Z','#eb9b7c','#ad5844',2.3)
path('M-104 -9 C-100 -26 -92 -34 -79 -39 C-89 -8 -70 15 -67 3 C-62 -7 -82 -46 -54 -46 C-41 -46 -57 -3 -40 5 C-23 9 -45 -42 -26 -42 C-7 -41 -21 10 -5 14 C10 12 -9 -38 8 -36 C28 -34 10 13 27 12 C41 10 24 -38 42 -40 C59 -43 43 2 59 0 C72 -3 56 -44 74 -46 C90 -46 78 -20 88 -15 Q99 -11 97 -29 Q116 -5 94 15 C79 33 90 -8 76 -6 C64 -5 82 26 58 35 C43 41 57 10 44 10 C33 10 44 38 28 41 C8 44 23 21 10 21 C-3 22 10 46 -9 40 C-21 38 -10 10 -25 9 C-36 10 -20 38 -36 36 C-52 34 -42 13 -55 12 C-68 13 -50 36 -73 33 C-94 33 -81 7 -94 4 Q-99 3 -99 13 Q-106 4 -104 -9Z','#ffe2ba','#b9624e',1.9)
reset()
txt(980,680,'↓ Oxidative injury',24,ink,1)
line(-294,737,1155,737,'#dde4ea',1)
dashed('M-92 767 L-34 767',(-41,767,-21,767));txt(-4,775,'Proposed pathway',22,ink,0,'start')
dashed('M299 767 L355 767');line(358,755,358,779,hyp,3.5);txt(378,775,'Proposed inhibition',22,ink,0,'start')
ach(690,766,7);txt(708,775,'Acetylcholine (ACh)',22,ink,0,'start')
def fish():
 path('M-50 0 Q-28 -23 19 -10 L43 -22 Q35 -2 43 18 L18 7 Q-22 25 -50 0Z','#bad6de',sub,1.7)
 path('M-9 -13 L-2 -24 L12 -10 M-6 13 L9 20 L9 9','#eab963',sub,1.3)
 for i in [-5,1,7]:path(f'M-32 {i} Q-12 {i-4} 25 {i*.64}',None,'#436288',3)
 dot(-38,-3,3,ink)
def mouse():
 path('M-16 2 C-48 -15 -65 27 -30 26 Q-6 26 -9 32',None,'#c08b83',2.7)
 ell(-1,1,30,20,'#b5c1cb',sub)
 path('M7 13 Q0 -8 16 -11 Q30 -14 44 10 Q39 17 12 15','#c5d1d9',sub,1.5)
 dot(14,-11,10,'#b5c1cb',sub);dot(14,-11,6,'#e3aaa2');dot(29,1,2.9,ink);dot(43,10,2.6,red)
 ell(-10,20,8,2.6,'#d6a29a');ell(19,17,6,2.5,'#d6a29a')
def person():
 path('M-30 24 Q-30 6 -10 4 L-9 -6 L10 -6 L10 4 Q31 6 31 24Z','#6398b5',sub,1.4)
 path('M-9 -10 L-9 5 Q0 15 9 5 L9 -10','#dfaa85',sub,1)
 ell(0,-15,14,18,'#eec29e',sub,1.3)
 path('M-14 -12 Q-21 -34 -1 -35 Q18 -36 14 -13 L8 -24 Q3 -18 -10 -21Z',ink)
def read(f):
 with open(f+'.csv') as stream:return list(csv.DictReader(stream))
docks=[r for r in read('modes') if r['compound']=='quercetin' and r['rank']=='1' and r['batch']=='poses']
rim=[r for r in read('poses') if r['mode']=='1' and r['site']=='rim']
rna=read('panel');q=next(r for r in rna if r['drug']=='Quercetin')
assert len(docks)==9 and len(rim)==6 and len(rna)==218
assert sum(float(r['panel'])>float(q['panel']) for r in rna)==0
hits=sum(int(r['entrance_contacts'])>0 for r in docks)
both=sum(max(float(r['E185']),float(r['D160']))<=4 for r in rim)
print(hits,both,q['panelRank'])
add(Rect(-320,0,321,737,**style(white,None,0)))
line(-2,24,-2,265,'#ccdadb',1.5)
line(-2,490,-2,713,'#ccdadb',1.5)
txt(-293,43,'AChE docking',26,teal,1,'start')
txt(-293,74,'Median Vina score (kcal/mol)',19,sub,0,'start')
for i,(s,label,fn) in enumerate([('fish','Zebrafish',fish),('human','Human',person),('mouse','Mouse',mouse)]):
 y=122+59*i
 vals=[float(r['score']) for r in docks if r['target']==s]
 assert len(vals)==3
 group(-258,y,.68);fn();reset()
 txt(-206,y+7,label,21,ink,0,'start');txt(-28,y+7,f'−{abs(np.median(vals)):.2f}',22,teal,1,'end')
line(-293,275,-27,275,'#c6ddda',1.5)
txt(-293,308,f'{hits}/9 top poses contacted',21,teal,1,'start')
txt(-293,334,'the gorge entrance',21,teal,1,'start')
line(-15,307,49,307,teal,1.7);dot(49,307,3.3,teal)
txt(-293,421,'Mouse cortical RNA',25,teal,1,'start')
txt(-293,452,'Reanalysis · GSE110256',19,sub,0,'start')
for i,key in enumerate(['Hmox1','Osgin1','Txnrd1','Gclc']):
 y=496+i*36;val=float(q[key.upper()])
 txt(-293,y+6,key,20,ink,2,'start')
 add(Rect(-207,y-8,val*42,16,**style('#489b92',None,0)))
 txt(-29,y+6,f'+{val:.2f}',19,teal,1,'end')
line(-207,480,-207,617,sub,1)
txt(-149,639,'log2 fold change',18,sub)
txt(-293,680,'1st of 218 compounds',23,teal,1,'start')
txt(-293,707,'Four-gene score · 8 h',19,sub,0,'start')
line(-14,581,45,581,teal,1.7);dot(45,581,3.3,teal)
purple='#55497e'
line(835,303,875,303,purple,1.7);dot(835,303,3.3,purple)
txt(884,259,'α7 chimera docking',23,purple,1,'start')
txt(884,286,f'{both}/6 top poses within 4 Å of',19,ink,0,'start')
txt(884,310,'both calcium-site carboxylates',19,ink,0,'start')
renderPDF.drawToFile(d,'../Graphical-abstract.pdf')
renderSVG.drawToFile(d,'../Graphical-abstract.svg')
s=Path('../Graphical-abstract.svg')
s.write_text(s.read_text().replace('Arial-Bold;','Arial, sans-serif; font-weight:bold;').replace('Arial-Italic;','Arial, sans-serif; font-style:italic;').replace('<title>...</title>','<title>How might quercetin protect neurons?</title>').replace('<desc>...</desc>','<desc>Cross-species acetylcholinesterase docking, alpha7 chimera docking and mouse cortical RNA reanalysis. Dashed arrows indicate hypotheses.</desc>'))
