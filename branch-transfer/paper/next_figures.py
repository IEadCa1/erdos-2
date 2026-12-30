"""Examples for adjacent cutoffs, the two parity intervals, and counting."""

from build import blue, box, green, ink, line, m, pale, red, rule, slate, text, white
from current_figures import cell
from late_figures import label


def panel(c,w,y,zh,en,cn):
    box(c,m,y,w-2*m,132,pale)
    label(c,m+13,y+111,en,cn,zh,True,ink,size=9.8)


def extension(c,w,y,zh=None):
    panel(c,w,y,zh,"Extending a unit price from modulus 4 to modulus 8",
          "把一单位的价格从模四延长到模八")
    x=m+37
    for i in (0,8,16):
        line(c,x,y+26+i*4,x+185,y+26+i*4,rule,.6)
        text(c,x-8,y+23+i*4,str(i),8,"R",slate,"r")
    line(c,x,y+26,x,y+90,slate)
    for j,a in enumerate(("0","1/2","1")):
        text(c,x+92*j,y+12,a,8,"R",ink,"c")
    line(c,x+92,y+26,x+92,y+58,green)
    line(c,x,y+58,x+92,y+58,green,2.6)
    line(c,x+92,y+58,x+184,y+90,red,2.6)
    c.setFillColor(green)
    c.circle(x+92,y+58,3,fill=1,stroke=0)
    x=m+250
    label(c,x,y+78,"Through the halfway point","延长的质量至多为一半",zh,True,green)
    label(c,x,y+62,"The reserve stays at 8.","误差系数始终为 8。",zh)
    label(c,x,y+39,"Beyond one half","超过一半以后",zh,True,red)
    label(c,x,y+23,"The reserve rises as 16w.","误差系数随延长质量线性上升。",zh)


def cutoffs(c,w,y,zh=None):
    panel(c,w,y,zh,"Each request must have reached all earlier digits",
          "通过任意一层前，必须先经过它之前的每一层")
    for i,(a,b) in enumerate(((.2,.6),(.6,.6),(.1,.1))):
        x=m+48
        v=y+83-25*i
        text(c,x-12,v-3,str(i+1),8.8,"B",ink,"r")
        box(c,x,v-5,b*235,10,green,1)
        box(c,x,v-5,a*235,10,blue,1)
        text(c,x+152,v-3,f"{a:.1f}   /   {b:.1f}",8.5,"B",ink)
    box(c,m+273,y+77,12,10,blue,1)
    label(c,m+291,y+78,"Requested","请求通过的质量",zh,True,blue,size=8.3)
    box(c,m+273,y+53,12,10,green,1)
    label(c,m+291,y+54,"Extra at an earlier level","前面一层须多保留的部分",zh,True,green,size=8.3)
    label(c,m+273,y+26,"Read from digit 3 back to 1.","从第三位倒推到第一位。",zh,size=8.4)


def intervals(c,w,y,zh=None):
    panel(c,w,y,zh,"Two endpoint tests   /   direct recurrence at 12 391",
          "在 12,391 处使用直接递推时的两组端点")
    left=m+18
    top=.0056571860547221
    x=left+401*.00425/top
    right=left+401
    line(c,left,y+61,right,y+61,rule,2.1)
    for j,(l,r,k)in enumerate(((left,x,green),(x,right,blue))):
        line(c,l,y+61,r,y+61,k,3)
        label(c,(l+r)/2,y+78,"First form" if not j else "Second form",
              "第一张矩阵" if not j else "第二张矩阵",zh,True,k,"c",8.8)
    for a,t,side in [(left,"0","l"),(x,"0.00425","c"),(right,"0.00565719","r")]:
        line(c,a,y+54,a,y+68,ink,1)
        text(c,a,y+38,t,8.5,"B",ink,side)
    label(c,left,y+15,"Choose the assignment order before locating the realized imbalance.",
          "先固定分配次序，两段都通过后再使用实际奇偶差。",zh,color=slate,size=8.5)


def occupancy(c,w,y,zh=None):
    panel(c,w,y,zh,"Both distributions have mass 3/4   /   cells in residue order",
          "按余数顺序排列，两行各有四分之一的空位")
    for j,t in enumerate(["0","1","2","3"]):
        text(c,m+60+43*j,y+87,t,8.8,"B",slate,"c")
    for k,row in enumerate(((.5,0.,.25,0.),(0.,.25,.5,0.))):
        pos=y+64-k*32
        text(c,m+17,pos-3,["u","v"][k],10,"B",ink)
        for j,value in enumerate(row):
            x=m+60+43*j
            box(c,x-19,pos-10,38,20,white,1)
            if value:
                cell(c,x,pos,38,"1/4" if value==.25 else "1/2",green if j==2 else blue)
            else:
                text(c,x,pos-3,"0",9,"R",slate,"c")
    line(c,m+237,y+17,m+237,y+91)
    label(c,m+251,y+73,"The only common residue is 2.","两行只在余数 2 相遇。",zh,True,green)
    text(c,m+251,y+49,"4 × (1/4) × (1/2) = 1/2",10,"B",ink)
    label(c,m+251,y+25,"The empty parts never agree.","空位之间不计作相遇。",zh)


def weights(c,w,y,zh=None):
    panel(c,w,y,zh,"A single charge changes the two neighboring coefficients",
          "在相邻的两个深度上，费用一加一减")
    line(c,m+115,y+68,m+205,y+68,green,1.5)
    line(c,m+246,y+68,m+332,y+68,blue,1.5)
    for j,(a,t,col) in enumerate(((80,"e - 1",green),(220,"price",ink),(362,"e",blue))):
        if j==1 and zh:
            box(c,m+a-35,y+57,70,22,ink,2)
            label(c,m+a,y+64,t,"本层费率",zh,True,white,"c",9.)
        else:
            cell(c,m+a,y+68,70,t,col)
    text(c,m+80,y+39,"+1",12,"B",green,"c")
    text(c,m+362,y+39,"-2",12,"B",blue,"c")
    label(c,w/2,y+15,"Multipliers after division by each root probability",
          "图中倍数已分别除以该层的根概率。",zh,False,slate,"c",8.4)


def masses(c,w,y,zh=None):
    panel(c,w,y,zh,"Three binary levels   /   the cost of the same contrast bound",
          "同一个误差上界在三个二进制层上的费用")
    for j,(a,b,d)in enumerate([("1","1","1"),("2","1/8","1/4"),("4","1/32","1/8")]):
        x=m+20+j*107
        label(c,x,y+83,"Level "+str(j+1),"第 "+str(j+1)+" 层",zh,True,slate)
        text(c,x,y+56,f"{a} × {b}",9.2,"R",ink)
        cell(c,x+24,y+28,48,d,green if not j else blue)
    line(c,m+322,y+14,m+322,y+93)
    label(c,m+376,y+75,"Sum","合计",zh,True,green,"c",9.)
    text(c,m+376,y+36,"11/8",16,"B",ink,"c")


def census(c,w,y,zh=None):
    panel(c,w,y,zh,"Necessary counts of original moduli   /   in trillions",
          "原始模数数量的必要下界，单位为万亿")
    for j,(s,d) in enumerate([("3 - 19",12.029917032670),("4 - 19",8.783890559851)]):
        yy=y+83-31*j
        text(c,m+17,yy-3,s,9.2,"B",ink)
        box(c,m+74,yy-7,275*d/12.03,14,green if not j else blue,2)
        text(c,m+361,yy-3,f"{d:.3f}",9.2,"B",ink)
    label(c,m+17,y+16,"The second group lies inside the first. Do not add the counts.",
          "左列是大素因子的个数。第二组包含在第一组内，两个下界不能相加。",zh,size=8.4)
