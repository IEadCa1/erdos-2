from pathlib import Path
import os, io, sys
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase import pdfmetrics
from pypdf import PdfReader, PdfWriter
from math import cos,sin,pi

# Page furniture and explanatory figures. The math body is typeset by XeLaTeX.
font=os.environ.get("NOTE_CJK",r"C:\Windows\Fonts\msyh.ttc")
pdfmetrics.registerFont(TTFont("Label",font,subfontIndex=0))
# Latin fonts are embedded as subsets as well.
pdfmetrics.registerFont(TTFont("Latin",os.environ.get("NOTE_LATIN",r"C:\Windows\Fonts\arial.ttf")))
pdfmetrics.registerFont(TTFont("LatinB",os.environ.get("NOTE_BOLD",r"C:\Windows\Fonts\arialbd.ttf")))
ink='#173344'
gray='#587080'
teal='#006960'
teal2='#378E86'
pale='#EAF5F3'
light='#EDF2F5'
rust='#9D472B'
line='#BCD0CF'
cs=HexColor

def label(c,x,y,s,size=9,col=gray,align='left',font='Label'):
    c.setFillColor(cs(col))
    c.setFont(font,size)
    {'left':c.drawString,'right':c.drawRightString,'center':c.drawCentredString}[align](x,y,s)

def stroke(c,x1,y1,x2,y2,col=line,w=.7):
    c.setStrokeColor(cs(col));c.setLineWidth(w);c.line(x1,y1,x2,y2)

def roundrect(c,x,y,w,h,r=2,col=pale):
    c.setFillColor(cs(col));c.roundRect(x,y,w,h,r,fill=1,stroke=0)

def dot(c,x,y,s,kind=False):
    c.setFillColor(cs(teal if not kind else ink));c.circle(x,y,12,stroke=0,fill=1)
    label(c,x,y-3.3,s,9.4,'#ffffff','center','LatinB')

def draw_conflict(c,w,pad):
    # Two sets of relations. Solid edges seek equal parities.
    left=pad+102;right=w-pad-102
    y=190
    x0,x1=w/2-8,w/2+8
    roundrect(c,pad,96,x0-pad,176,5,pale)
    roundrect(c,x1,96,x0-pad,176,5,light)
    label(c,left,249,'同一标签约束两个顶点',10,ink,'center')
    label(c,right,249,'同一奇偶性只有两个余数',10,ink,'center')
    stroke(c,left,y+30,left-52,y-21,teal2,1.5)
    stroke(c,left,y+30,left+52,y-21,teal2,1.5)
    c.setDash(3,2);stroke(c,left-52,y-21,left+52,y-21,rust,1.6);c.setDash()
    for dx,s in [(-52,'A'),(52,'B')]:dot(c,left+dx,y-21,s)
    dot(c,left,y+30,'y',True)
    label(c,left,130,'实线要求同奇偶，虚线要求异奇偶',8.8,gray,'center')
    label(c,left,114,'至少有一条边产生代价',8.8,teal,'center')
    for dx,s in [(-50,'B'),(0,'B'),(50,'C')]:dot(c,right+dx,221,s)
    for dx,s in [(-40,'0'),(40,'2')]:
        roundrect(c,right+dx-22,159,44,24,3,'#FFFFFF')
        label(c,right+dx,165,s,12,ink,'center','LatinB')
    label(c,right,191,'分配到偶数余数',8,gray,'center')
    label(c,right,130,'三个顶点同为偶数时',8.8,gray,'center')
    label(c,right,114,'至少一对模 4 相同',8.8,rust,'center')

def draw_packing(c,w,pad):
    y=82; h=127; width=w-2*pad
    roundrect(c,pad,y,width,h,4,light)
    label(c,pad+12,y+h-19,'9 个剩余分支上的 28 个余数',10,ink)
    label(c,w-pad-12,y+h-19,'每个余数按 1/2 计',9,gray,'right')
    x=pad+12;k=(width-24)/9
    for i in range(9):
        n=3 if i<8 else 4
        for j in range(n):
            roundrect(c,x+i*k+3,y+54+10*j,k-6,7.5,1,teal2 if i<8 else rust)
        label(c,x+(i+.5)*k,y+35,'1/8' if i<8 else '1/16',9,ink,'center','Latin')
    label(c,pad+12,y+12,'各列下方是该分支保留的比例。实际余数严格小于 1/2，因此实际漏量更大。',8.6,gray)

def draw_sort(c,w,pad):
    y=115; width=w-2*pad
    roundrect(c,pad,y,width,159,4,pale)
    label(c,pad+16,y+135,'相邻交换如何让一份证书覆盖所有初始顺序',10.5,ink)
    for j,(seq,note) in enumerate([([3,7,2,5,11],'先把 2 与 7 交换'),([3,2,7,5,11],'再把 2 与 3 交换'),([2,3,7,5,11],'2 归位后，按同一规则处理后面的素数')]):
        for i,t in enumerate(seq):
            x=pad+16+i*36
            roundrect(c,x,y+98-29*j,30,21,2,teal if t==2 else '#FFFFFF')
            label(c,x+15,y+104-29*j,str(t),10,'#FFFFFF' if t==2 else ink,'center','LatinB')
        label(c,pad+215,y+103-29*j,note,9,gray)
    label(c,pad+16,y+14,'示意只画前五项。每步用该次交换可能增加的费用来控制总变化。',8.8,gray)

def draw_match(c,w,pad):
    y=100; width=w-2*pad
    roundrect(c,pad,y,width,143,4,light)
    label(c,pad+13,y+120,'配对代价的上限',10,ink)
    label(c,w-pad-13,y+120,'柱顶为百万分数，向上取整',8,gray,'right')
    vals=[5140.598,2025.367,908.966,582.472,335.109,283.059,215.730,197.121,162.420,128.732,123.032]
    k=(width-24)/11
    stroke(c,pad+12,y+31,w-pad-12,y+31)
    for j,v in enumerate(vals):
        x=pad+12+(j+.5)*k
        top=y+31+v/86
        roundrect(c,x-11,y+31,22,top-y-31,.5,teal if not j else teal2)
        label(c,x,top+5,str(int(v)+1),8,ink,'center','Latin')
        label(c,x,y+14,str([2,3,5,7,11,13,17,19,23,29,31][j]),9,gray,'center','LatinB')

def draw_rough(c,w,pad):
    y=107; width=w-2*pad
    roundrect(c,pad,y,width,154,4,light)
    label(c,pad+16,y+130,'分组示例    /    两个模数可以有相同的大素因子部分',10.4,ink)
    label(c,pad+75,y+106,'小素因子部分 a',9,gray,'center')
    label(c,pad+227,y+106,'大素因子部分 m',9,gray,'center')
    label(c,w-pad-77,y+106,'计重数后的次数',9,gray,'center')
    for i,a in enumerate(['2 × 2 × 2 × 2 × 3','5 × 7']):
        pos=y+75-i*30
        roundrect(c,pad+15,pos,120,24,2,'#FFFFFF')
        label(c,pad+75,pos+8,a,10.2,ink,'center','LatinB')
        label(c,pad+147,pos+7,'×',13,gray,'center','Latin')
        roundrect(c,pad+160,pos,136,24,2,teal)
        label(c,pad+228,pos+8,'37 × 37 × 41 × 41',10.2,'#FFFFFF','center','LatinB')
        label(c,w-pad-77,pos+7,'4',12,ink,'center','LatinB')
    label(c,pad+16,y+18,'这里有两条模数，但只计作一个不同的 m。两条都计入一千万条的规模估计。',9,gray)

def draw_flow(c,w,pad):
    def arr(x,y,xx,yy,col=teal2,number=None):
        dx,dy=xx-x,yy-y
        d=(dx*dx+dy*dy)**.5
        ux,uy=dx/d,dy/d
        x0,y0=x+ux*14,y+uy*14
        x1,y1=xx-ux*14,yy-uy*14
        stroke(c,x0,y0,x1,y1,col,1.4)
        for side in (1,-1):
            stroke(c,x1,y1,x1-6*ux+side*3*uy,y1-6*uy-side*3*ux,col,1.4)
        if number is not None:
            cx=(x0+x1)*.5
            cy=(y0+y1)*.5
            roundrect(c,cx-11,cy-6.6,22,13.2,1,'#FFFFFF')
            label(c,cx,cy-3.1,number,8.7,col,'center','LatinB')
    y=96
    roundrect(c,pad,y,w-pad*2,212,4,light)
    x1,x2,x3,x4=pad+45,pad+169,w-pad-168,w-pad-45
    for x,name in [(x1,'源点'),(x2,'列'),(x3,'历史'),(x4,'汇点')]:
        label(c,x,y+186,name,9.5,ink,'center')
    m=y+111
    for x,dy,s0,style in [(x1,0,'S',True),(x2,45,'A',False),(x2,0,'B',False),(x2,-45,'C',False),(x3,28,'1',True),(x3,-28,'2',True),(x4,0,'T',True)]:
        dot(c,x,m+dy,s0,style)
    for yy,pr in [(45,'3/3'),(0,'2/2'),(-45,'2/4')]:
        arr(x1,m,x2,m+yy,teal,pr)
    for u,v,pr in [(45,28,'3/5'),(0,28,'2/5'),(0,-28,'0/2'),(-45,-28,'2/3')]:
        arr(x2,m+u,x3,m+v,teal if pr!='0/2' else gray,pr)
    arr(x3,m+28,x4,m,teal,'5/6')
    arr(x3,m-28,x4,m,teal,'2/2')
    label(c,pad+14,y+16,'每条边标注实际流量 / 容量。汇点共收到 5 + 2 = 7。零容量的边略去。',9,gray)

def draw_projection(c,w,pad):
    y=128
    width=w-pad*2
    roundrect(c,pad,y,width,273,5,light)
    label(c,pad+15,y+248,'31 个分支上的真实投影与嵌套重排',10.5,ink)
    # Height counts p-residues covered. Extra multiplicity on the exceptional
    # branch is indicated by its count and need not be drawn to scale.
    start=pad+17
    dx=(width-34)/31
    for ty,tt in [(138,'实际投影'),(39,'先将模 31 的条件排齐')]:
        label(c,pad+17,y+ty+64,tt,9.6,ink)
        label(c,w-pad-17,y+ty+64,'每个分支各有 37 条' if ty==138 else '1 个分支有 607 条，其余各有 18 条',8.5,gray,'right')
        for j in range(31):
            x=start+j*dx
            roundrect(c,x,y+ty,dx-2,48,1,'#ffffff')
            roundrect(c,x,y+ty,dx-2,23,1,teal)
            if ty==138 or j==0:
                roundrect(c,x,y+ty+24,dx-2,24,1,teal2 if ty==138 else rust)
        if ty==39:
            stroke(c,start+5,y+ty+49,start+5,y+ty+55,rust,1.6)
            label(c,start+13,y+ty+50,'607',8,rust,'left','LatinB')
    label(c,pad+17,y+13,'深绿为 18 条公共行。下图红色部分只表示重叠集中在首支，高度未按重数缩放。',8.7,gray)

def make(which,dest):
    reader=PdfReader(which+'.pdf')
    writer=PdfWriter()
    writer.clone_document_from_reader(reader)
    total=len(reader.pages)
    tag={'paper':'01','upper':'02','structure':'03','flow':'04','transfer':'05'}[which]
    title={'01':'固定比较法的障碍','02':'模四相容性与最小模数上界','03':'大素因子分组与覆盖规模','04':'网络流与模数倒数和','05':'一万门槛下的重排误差'}[tag]
    pad=73.7 if tag=='02' else 65.2
    writer.add_metadata({'/Title':title,'/Subject':'整数覆盖系统研究札记 '+tag,'/Author':'OpenAI Codex · research draft'})
    for number,pg in enumerate(writer.pages,1):
        w,h=map(float,(pg.mediabox.width,pg.mediabox.height))
        buf=io.BytesIO()
        c=Canvas(buf,pagesize=(w,h),initialFontName="Latin")
        stroke(c,pad,h-49,w-pad,h-49)
        stroke(c,pad,h-49,pad+30,h-49,teal,1.6)
        label(c,pad,h-38,'整数覆盖系统研究札记',8.5,teal)
        label(c,w-pad,h-38,title,8.5,gray,'right')
        stroke(c,pad,49,w-pad,49)
        label(c,pad,31,'C90',9,teal,'left','LatinB')
        label(c,pad+28,31,'计算辅助证明草稿   /   待独立复核',8,gray)
        label(c,w-pad,31,f'{number:02d}   /   {total}',9,ink,'right','Latin')
        if tag=='02' and number==7:draw_conflict(c,w,pad)
        if tag=='01' and number==13:draw_packing(c,w,pad)
        if tag=='01' and number==14:draw_sort(c,w,pad)
        if tag=='01' and number==16:draw_match(c,w,pad)
        if tag=='03' and number==1:draw_rough(c,w,pad)
        if tag=='04' and number==4:draw_flow(c,w,pad)
        if tag=='05' and number==3:draw_projection(c,w,pad)
        c.save();buf.seek(0)
        pg.merge_page(PdfReader(buf).pages[0])
    with open(dest,'wb') as f:writer.write(f)

if __name__=='__main__':
    make('paper','01-obstruction.pdf')
    make('upper','02-upper.pdf')

    make('structure','03-structure.pdf')
    make('flow','04-flow.pdf')
    make('transfer','05-transfer.pdf')
