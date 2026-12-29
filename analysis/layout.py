"""Report typography and table helpers."""
from pathlib import Path
import csv

from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
for key,mac,linux in zip('rsbt',['Georgia','Arial','Arial Bold','Georgia Bold'],['Serif-Regular','Sans-Regular','Sans-Bold','Serif-Bold']):
    file=Path('/System/Library/Fonts/Supplemental',mac+'.ttf')
    if not file.exists():file=Path('/usr/share/fonts/truetype/liberation','Liberation'+linux+'.ttf')
    fm.registerFont(TTFont(key,str(file)))
ink='#202933'; grey='#505e68'; blue='#21547f'; red='#ad4825'; light='#c4cdd1'
def data(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
def text(c,x,y,v,size=12,font='s',color=ink,a='left'):
    c.setFillColor(HexColor(color));c.setFont(font,size)
    {'left':c.drawString,'mid':c.drawCentredString,'right':c.drawRightString}[a](x,y,str(v))
def line(c,x,y,X,Y,color=light,w=.7):
    c.setStrokeColor(HexColor(color));c.setLineWidth(w);c.line(x,y,X,Y)
