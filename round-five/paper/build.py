"""Rebuild the research note. Requires ReportLab and pdflatex with newpx."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copyfile
from subprocess import run
import os,sys

from reportlab.lib.colors import HexColor
from reportlab.pdfgen.canvas import Canvas

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from collision import family,inner

def figure(path):
    a,b=family(2)
    t=family(3)
    if inner(a,b)!=0 or sum(inner(t[i],t[j])for i in range(3)for j in range(i))!=9:
        raise ValueError("changed construction")
    C=Canvas(str(path),pagesize=(450,128),invariant=1)
    C.setTitle("Two ways of coupling uniform marginals")
    C.setAuthor("Taiheng Zhou")
    ink=HexColor('#162F37')
    dark=HexColor('#005A54')
    warm=HexColor('#BD5F28')
    pale=HexColor('#EEF2F2')
    def label(x,y,s,size=9,bold=False,shade=ink,center=True):
        C.setFont("Helvetica-Bold" if bold else "Helvetica",size)
        C.setFillColor(shade)
        (C.drawCentredString if center else C.drawString)(x,y,s)
    def table(t,x,tag,shared):
        w=16
        label(x+24,93,tag,8.4,True)
        for i,row in enumerate(t):
            for j,value in enumerate(row):
                y=74-i*w
                left=x+j*w
                C.setFillColor((warm if shared and i==3 else dark) if value else pale)
                C.roundRect(left,y,14,14,1.8,stroke=0,fill=1)
                label(left+7,y+4.1,str(value) if value else ".",8.6,True,
                      HexColor("#FFFFFF") if value else HexColor("#56666D"))
    label(86,113,"Disjoint pair",10,True,dark)
    table(a,27,"A",False);table(b,97,"B",False)
    label(86,7,"No common positive cell",9,False,ink)
    C.setStrokeColor(HexColor("#D4DFDF"));C.setLineWidth(.65);C.line(178,6,178,121)
    label(316,113,"Optimal triple",10,True,dark)
    for i,x in enumerate((219,292,365)):table(t[i],x,("A","B","C")[i],True)
    label(316,7,"All three tables share the bottom row",9,False,ink)
    C.showPage();C.save()

def main():
    out=HERE.parent/'output'/'pdf'
    out.mkdir(exist_ok=True,parents=True)
    stem='Common-residue-labels'
    temp=Path(os.environ.get("C90_PAPER_TMP",HERE.parent/'tmp'/'pdfs'))
    temp.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=temp)as name:
        d=Path(name)
        copyfile(HERE/'paper.tex',d/'paper.tex')
        figure(d/'grids.pdf')
        env=dict(os.environ,SOURCE_DATE_EPOCH="1798675200",FORCE_SOURCE_DATE="1")
        for i in range(2):
            run(['pdflatex','-no-shell-escape','-interaction=nonstopmode',
                 '-halt-on-error','paper.tex'],cwd=d,env=env,check=True)
        log=(d/'paper.log').read_text(errors='replace')
        if any(msg in log for msg in ("Overfull","undefined references","Missing character:")):
            raise ValueError("Inspect the TeX warnings")
        copyfile(d/'paper.pdf',out/(stem+'.pdf'))
        print("Built",stem+'.pdf')
if __name__=='__main__':main()
