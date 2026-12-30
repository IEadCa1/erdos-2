"""Constructed diagrams for signed counts and exact parameter regions."""

from reportlab.lib.colors import HexColor
from build import box, line, text, m, pale, slate, white, ink, green, blue, red, rule

def groups(c,w,y):
    box(c,m,y,w-2*m,174,pale)
    text(c,m+15,y+150,"Two probabilities on every unordered pair",10,"B",ink)
    x=m+34
    for i in range(6):
        text(c,x-12,y+116-18*i,str(i+1),8.4,"B",slate,"c")
        text(c,x+9+18*i,y+133,str(i+1),8.4,"B",slate,"c")
        for j in range(6):
            col=white if i==j else (blue if (i<4)==(j<4) else green)
            box(c,x+j*18+1,y+109-18*i,16,16,col,2)
            if i==j:text(c,x+j*18+9,y+114-18*i,"+" if j<4 else "-",10,"B",ink,"c")
    x=m+170
    line(c,x-12,y+18,x-12,y+132,rule)
    text(c,x,y+114,"Rows 1 to 4 carry +, rows 5 and 6 carry -.",9,"R",slate)
    for j,(name,v,amount,col)in enumerate([
        ("Same group","2/5","1/10",blue),("Different groups","3/5","1/5",green)]):
        u=y+66-j*23
        box(c,x,u-2,9,9,col,1)
        text(c,x+17,u,name,8.8,"B",ink)
        text(c,x+155,u,v,9,"R",ink,"c")
        text(c,x+228,u,amount,9,"R",ink,"c")
    text(c,x+155,y+87,"Parity",8.6,"R",slate,"c")
    text(c,x+228,y+87,"Mod 4",8.6,"R",slate,"c")
    text(c,x,y+18,"Every five-row restriction has a joint law.",9.1,"B",green)


def blocks(c,w,y):
    box(c,m,y,w-2*m,138,pale)
    text(c,m+14,y+113,"Two ways to couple four plus rows and four minus rows",10,"B",ink)
    for p,head in enumerate(["Four opposite pairs","One balanced block"]):
        left=m+14+p*212
        text(c,left,y+91,head,9.2,"B",slate)
        for i,row in enumerate(((0,0,1,3),(2,2,3,1)) if p==0 else ((0,0,1,1),(2,2,3,3))):
            text(c,left+5,y+68-i*21,"+" if not i else "-",10,"B",ink)
            for j,a in enumerate(row):
                box(c,left+23+39*j,y+63-i*21,35,17,blue if not i else green,2)
                text(c,left+40+39*j,y+68-i*21,str(a),9,"B",white,"c")
        text(c,left,y+17,"Each column cancels" if not p else "Shuffle each row separately",8.7,"R",slate)
    line(c,m+214,y+15,m+214,y+103,rule)


def region(c,w,y,zh=None):
    # Cut through (1/5,13/80), (4/35,1/5) for the repair polygon.
    # The full law inequality is lambda+2 mu <= 7/15.
    span=w-2*m
    box(c,m,y,span,274,pale)
    left,bottom,side=m+41,y+40,186
    def lab(x,z,e,a,size=8.9,style="R",col=slate,align="l"):
        if zh:zh(c,x,z,a,size+.5,col,align)
        else:text(c,x,z,e,size,style,col,align)
    def pos(x,t):
        return left+x*side,bottom+t*side
    def draw(points,col):
        p=c.beginPath()
        p.moveTo(*pos(*points[0]))
        for pt in points[1:]:p.lineTo(*pos(*pt))
        p.close()
        c.setFillColor(col);c.drawPath(p,stroke=0,fill=1)
    full=HexColor("#A9D9D2"); partial=HexColor("#EFC583"); fail=HexColor("#EACDCB")
    lab(m+13,y+250,"Six rows, four positive signs","六行中四行取正号",10,"B",ink)
    draw([(0,0),(1,0),(1,1),(0,1)],fail)
    draw([(0,0),(1,0),(1,13/16),(4/7,1),(0,1)],partial)
    draw([(0,0),(1,0),(1,2/3),(1/3,1),(0,1)],full)
    for d in range(1,4):
        line(c,*pos(0,d/4),*pos(1,d/4),white,.38)
        line(c,*pos(d/4,0),*pos(d/4,1),white,.38)
    for x,z in [((0,1),(1,1)),((1,0),(1,1)),((0,0),(1,0)),((0,0),(0,1))]:
        line(c,*pos(*x),*pos(*z),slate,.8)
    line(c,*pos(1/3,1),*pos(1,2/3),green,1.3)
    line(c,*pos(4/7,1),*pos(1,13/16),red,1.3)
    for j,val in enumerate(["0","1/10","1/5"]):
        text(c,left+j*side/2,bottom-13,val,8,"R",slate,"c")
        text(c,left-5,bottom+j*side/2-2.5,val,8,"R",slate,"r")
    lab(left+side/2,y+9,"First magnitude","第一层参数",8.3,"R",ink,"c")
    lab(m+13,y+231,"Second magnitude","第二层参数",8.1,"R",ink)
    for x,t,name in [(5/8,15/16,"A"),(1,1,"B")]:
        u,v=pos(x,t)
        c.setFillColor(ink)
        c.circle(u,v,3.25,stroke=0,fill=1)
        text(c,u+5,v+5,name,9,"B",ink)
    x=m+253
    for j,(en,cn,color) in enumerate([
        ("Full law","整表可实现",full),
        ("Every deletion works","可逐项删除补全",partial),
        ("Some deletion fails","有单项删除也无法补全",fail)]):
        u=y+201-24*j
        box(c,x,u-1,12,9,color,1)
        lab(x+19,u,en,cn,8.8,"R",ink)
    line(c,x,y+131,w-m-13,y+131,rule)
    text(c,x,y+110,"A    (1/8, 3/16)",9,"B",ink)
    lab(x,y+94,"One entry can be omitted","可删任意一个带符号观测",8.5)
    text(c,x,y+66,"B    (1/5, 1/5)",9,"B",ink)
    lab(x,y+50,"One row can be omitted","删任意一行后可实现",8.5)


def draw(c,w,i):
    if i==81:groups(c,w,106)
    if i==88:blocks(c,w,98)
    if i==90:region(c,w,93)


def six_cells(c, w):
    """Six residue labels arranged by the two coprime projections."""
    y=302
    box(c,m,y,w-2*m,140,pale)
    text(c,m+14,y+119,"Six symbols, two different projections",10,"B",ink)
    x=m+49
    text(c,x+57,y+99,"Remainder modulo 3",8,"B",slate,"c")
    for i in range(3):
        text(c,x+i*39+18,y+85,str(i),8.3,"R",slate,"c")
    for j in range(2):
        z=y+54-31*j
        text(c,x-8,z+9,("Even","Odd")[j],8.6,"R",ink,"r")
        for i in range(3):
            v=i+3*((i-j)%2)
            box(c,x+39*i,z,36,27,blue if j==0 else green,2)
            text(c,x+39*i+18,z+8,str(v),10.5,"B",white,"c")
    line(c,m+187,y+15,m+187,y+105,rule)
    x=m+205
    text(c,x,y+94,"A pair like (0, 2) shares a row.",9.1,"R",ink)
    text(c,x,y+77,"A pair like (0, 3) shares a column.",9.1,"R",ink)
    text(c,x,y+60,"Only a shared cell gives equality modulo 6.",9.1,"R",ink)
    text(c,x,y+35,"Changing a row agreement while fixing",8.6,"B",green)
    text(c,x,y+22,"the mixed contrast also shifts the cell total.",8.6,"B",green)


def transfer_pair(c, w):
    """The four changes leave all one-position laws fixed."""
    y=422
    box(c,m,y,w-2*m,134,pale)
    text(c,m+13,y+113,"One opposite pair moves together",10,"B",ink)
    x=m+47
    for i in range(2):
        text(c,x+i*55+26,y+92,"y = "+str(i),9,"B",slate,"c")
        text(c,x-7,y+65-28*i,"x = "+str(i),8.5,"R",slate,"r")
        for j in range(2):
            box(c,x+i*55,y+57-28*j,52,25,green if i==j else red,2)
            text(c,x+i*55+26,y+65-28*j,"+ 1/2" if i==j else "− 1/2",9.4,"B",white,"c")
    text(c,x+53,y+13,"Each row and column sums to zero.",7.8,"R",slate,"c")
    line(c,m+182,y+13,m+182,y+101,rule)
    x=m+202
    text(c,x,y+91,"The changed coincidences",9.3,"B",ink)
    for k,tag in enumerate(("Positive row with k","Negative row with k")):
        z=y+66-18*k
        text(c,x,z,tag,8.6,"R",slate)
        text(c,x+132,z,"+1",9,"B",ink,"c")
        text(c,x+188,z,"+1" if k==0 else "−1",9,"B",green if k==0 else red,"c")
    text(c,x+132,y+78,"Raw",7.2,"R",slate,"c")
    text(c,x+188,y+78,"Signed",7.2,"R",slate,"c")
    text(c,x,y+19,"Example with a positive shared row k",8.3,"B",slate)
