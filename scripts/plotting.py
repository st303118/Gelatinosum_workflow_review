"""Draw the same scientific coordinates as SVG, vector PDF and 300-dpi PNG."""
from pathlib import Path
import csv,math,html,json,os
from PIL import Image,ImageDraw,ImageFont
from reportlab.pdfgen import canvas as pdfcanvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor

W=Path(__file__).resolve().parent
def font_path(variable,choices):
 paths=[os.environ.get(variable,'')]+choices
 return next(str(Path(p)) for p in paths if p and Path(p).is_file())
FONT=font_path('GEL_REVIEW_FONT',['/System/Library/Fonts/Supplemental/Arial.ttf','/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'])
BOLD=font_path('GEL_REVIEW_BOLD_FONT',['/System/Library/Fonts/Supplemental/Arial Bold.ttf','/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf'])
pdfmetrics.registerFont(TTFont('ArialReview',FONT));pdfmetrics.registerFont(TTFont('ArialReviewBold',BOLD))
SCALE=300/72
COL={'Rhodophyta_hit':'#008577','other_lineage_supported':'#6A8C9F','taxonomically_unresolved':'#BFC2C5','unassigned_to_assembly':'#EFEFEF'}
CLASSES=list(COL)[:3]
LABEL={'Rhodophyta_hit':'Rhodophyta-hit','other_lineage_supported':'Other-lineage support','taxonomically_unresolved':'Unresolved taxonomy','unassigned_to_assembly':'Unassigned to assembly'}
SAMPLES=['L2','L3','L7','L8','M2','M6','M7','M8','H1','H2','H7','H8']
def read(name):
 with (W/name).open() as f:return list(csv.DictReader(f,delimiter='\t'))
class Chart:
 def __init__(self,name,w,h):
  self.name=name;self.w=w;self.h=h;self.c=pdfcanvas.Canvas(str(W/(name+'.pdf')),pagesize=(w,h));self.c.setTitle(name.replace('_',' '));self.img=Image.new('RGB',(round(w*SCALE),round(h*SCALE)),'white');self.d=ImageDraw.Draw(self.img);self.svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{w/72:.3f}in" height="{h/72:.3f}in" viewBox="0 0 {w} {h}"><rect width="100%" height="100%" fill="white"/>'];self.fonts={}
 def text(self,x,y,s,size=10,color='#222222',anchor='start',bold=False):
  self.c.setFont('ArialReviewBold' if bold else 'ArialReview',size);self.c.setFillColor(HexColor(color))
  {'start':self.c.drawString,'middle':self.c.drawCentredString,'end':self.c.drawRightString}[anchor](x,self.h-y,s)
  k=(size,bold)
  if k not in self.fonts:self.fonts[k]=ImageFont.truetype(BOLD if bold else FONT,round(size*SCALE))
  font=self.fonts[k];width=self.d.textlength(s,font=font);left=x*SCALE-({'start':0,'middle':width/2,'end':width}[anchor]);self.d.text((left,y*SCALE),s,font=font,fill=color,anchor='ls')
  self.svg.append(f'<text x="{x:.3f}" y="{y:.3f}" font-family="Arial, sans-serif" font-size="{size}" font-weight="{"bold" if bold else "normal"}" text-anchor="{anchor}" fill="{color}">{html.escape(s)}</text>')
 def rect(self,x,y,w,h,color,border=None):
  self.c.setFillColor(HexColor(color))
  if border:self.c.setStrokeColor(HexColor(border));self.c.setLineWidth(.35)
  self.c.rect(x,self.h-y-h,w,h,stroke=int(border is not None),fill=1)
  self.d.rectangle((x*SCALE,y*SCALE,(x+w)*SCALE,(y+h)*SCALE),fill=color,outline=border,width=1)
  self.svg.append(f'<rect x="{x:.3f}" y="{y:.3f}" width="{w:.3f}" height="{h:.3f}" fill="{color}" stroke="{border or "none"}" stroke-width="0.35"/>')
 def line(self,pts,color='#999999',width=.5):
  p=self.c.beginPath();p.moveTo(pts[0][0],self.h-pts[0][1])
  for x,y in pts[1:]:p.lineTo(x,self.h-y)
  self.c.setStrokeColor(HexColor(color));self.c.setLineWidth(width);self.c.drawPath(p)
  self.d.line([(round(x*SCALE),round(y*SCALE)) for x,y in pts],fill=color,width=max(1,round(width*SCALE)))
  self.svg.append('<polyline points="'+' '.join(f'{x:.3f},{y:.3f}' for x,y in pts)+f'" fill="none" stroke="{color}" stroke-width="{width}"/>')
 def save(self):
  self.c.save();self.img.save(W/(self.name+'.png'),dpi=(300,300));(W/(self.name+'.svg')).write_text(''.join(self.svg)+'</svg>')
def legend(c,x,y,label,color):c.rect(x,y-8,11,8,color,border='#777777' if color=='#EFEFEF' else None);c.text(x+16,y,label,9)

