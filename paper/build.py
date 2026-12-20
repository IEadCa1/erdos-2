"""Compile the paper twice, then draw the running heads and parity witness."""
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import os, shutil
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pypdf import PdfReader, PdfWriter

here=Path(__file__).resolve().parent
for face,fn in [('Name','Vera.ttf'),('Bold','VeraBd.ttf')]:
    pdfmetrics.registerFont(TTFont(face,str(Path(reportlab.__file__).parent/'fonts'/fn)))
ink=HexColor('#172F42')
muted=HexColor('#496173')
sea=HexColor('#00665F')
grey=HexColor('#BDD0D0')
brick=HexColor('#924329')

def label(c,x,y,s,size=8,face='Name',color=ink,align='left'):
    c.setFillColor(color)
    c.setFont(face,size)
    {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[align](x,y,s)

def line(c,x,y,u,v,color=grey,size=.6):
    c.setStrokeColor(color)
    c.setLineWidth(size)
    c.line(x,y,u,v)

def parity(c,m,width):
    x=m+81
    y=144
    c.setFillColor(HexColor('#F0F6F5'))
    c.roundRect(m,85,width-2*m,140,3,fill=1,stroke=0)
    line(c,x-43,y-24,x,y+39,sea,1.1)
    line(c,x+43,y-24,x,y+39,sea,1.1)
    c.setDash(3,2)
    line(c,x-43,y-24,x+43,y-24,brick,1.3)
    c.setDash()
    for u,v,t in [(x-43,y-24,'A'),(x+43,y-24,'B'),(x,y+39,'y')]:
        c.setFillColor(ink if t=='y' else sea)
        c.circle(u,v,11,fill=1,stroke=0)
        label(c,u,v-3,t,9,'Bold',HexColor('#ffffff'),'center')
    line(c,m+160,103,m+160,207,grey)
    col=m+177
    label(c,col,198,'Figure 1. One witness',9.2,'Bold',sea)
    for i,s in enumerate(['A and B have disjoint odd supports. To avoid',
                           'both arc charges, their selected parities must',
                           'agree with the same label y. They then agree',
                           'with each other, triggering the pair charge.']):
        label(c,col,177-12*i,s,8.6)
    label(c,col,112,'The solid edges are arcs. The dashed edge is a pair.',8,'Name',muted)

def decorate(source,destination):
    reader=PdfReader(source)
    writer=PdfWriter()
    writer.clone_document_from_reader(reader)
    n=len(reader.pages)
    if n!=8:raise ValueError("The layout changed. Check the placement of the illustration.")
    for i,page in enumerate(writer.pages,1):
        width,height=map(float,(page.mediabox.width,page.mediabox.height))
        m=27*72/25.4
        buf=BytesIO()
        c=Canvas(buf,pagesize=(width,height),invariant=1,initialFontName="Name")
        line(c,m,height-49,width-m,height-49)
        line(c,m,height-49,m+28,height-49,sea,1.5)
        label(c,m,height-38,'C90   /   DISTINCT COVERING SYSTEMS',7.4,'Bold',sea)
        label(c,width-m,height-38,'A mod-four correction',8,'Name',muted,'right')
        line(c,m,47,width-m,47)
        label(c,m,30,'Taiheng Zhou',8,'Bold',ink)
        label(c,m+76,30,'Research draft   /   Awaiting independent review',7.7,'Name',muted)
        label(c,width-m,30,f'{i}   /   {n}',8,'Name',muted,'right')
        if i==5:parity(c,m,width)
        c.save()
        buf.seek(0)
        page.merge_page(PdfReader(buf).pages[0])
    with destination.open("wb") as out:writer.write(out)

if __name__=='__main__':
    with TemporaryDirectory(prefix='c90-paper-') as temp:
        d=Path(temp)
        shutil.copyfile(here/'mod-four.tex',d/'mod-four.tex')
        env=dict(os.environ,SOURCE_DATE_EPOCH="1797724800",TZ="UTC")
        for _ in range(2):
            run(['xelatex','-halt-on-error','-interaction=nonstopmode','mod-four.tex'],
                cwd=d,env=env,check=True)
        log=(d/'mod-four.log').read_text(errors='replace')
        if any(x in log for x in ('Overfull','Missing character','Undefined control sequence','There were undefined references')):
            raise ValueError('Check the LaTeX log before release')
        decorate(d/'mod-four.pdf',here/'mod-four.pdf')
