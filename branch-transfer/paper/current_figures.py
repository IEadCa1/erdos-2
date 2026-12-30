"""Bilingual vector illustrations for the common-column and parity arguments."""

from build import blue, box, green, ink, line, m, mint, pale, red, rule, slate, text, white
from late_figures import label


def frame(c,w,y,en,cn,zh,h=103):
    box(c,m,y,w-2*m,h,pale)
    label(c,m+12,y+h-18,en,cn,zh,True,green,size=9.3)


def cell(c,x,y,wide,s,bg,fg=white,sz=9.0):
    box(c,x-wide/2,y-10,wide,20,bg,2)
    text(c,x,y-3.2,s,sz,"B",fg,"c")


def overwrite(c,w,y,zh=None):
    frame(c,w,y,"An example with the low trit written first",
        "一个例子，最低的三进制位写在左边",zh)
    for j,num in enumerate(["14 175","14 586"]):
        pos=y+59-j*26
        text(c,m+16,pos-3,num,9,"B",ink)
        for k,v in enumerate(["2","0","1","2"]):
            if j and k:continue
            cell(c,m+91+35*k,pos,29,v,green if k==0 else blue)
    line(c,m+91,y+44,m+91,y+49,green,1.5)
    line(c,m+114,y+37,m+208,y+37,blue,1.)
    label(c,m+161,y+22,"unchanged","未改写",zh,color=blue,side="c",size=8.2)
    line(c,m+233,y+12,m+233,y+73)
    label(c,m+250,y+59,"The same residue modulo three","共同的模三余数为 2",zh,True,ink,size=8.4)
    label(c,m+250,y+39,"The second row reads one trit.","后一行只改写最左边的一位。",zh,size=8.5)
    label(c,m+250,y+21,"The other three survive.","余下三位仍符合前一行。",zh,size=8.5)


def twin(c,w,y,zh=None):
    frame(c,w,y,"One order on the shared columns","两张清单的公共列按同样的顺序插入",zh)
    for j,(en,cn) in enumerate([("Full","完整"),("Filtered","删减后")]):
        pos=y+59-j*29
        label(c,m+13,pos-3,en,cn,zh,True,ink,size=8.4)
        for k,v in enumerate(["A","B","C","D","E","F"]):
            x=m+82+k*34
            mark=k in (1,4)
            if not j or not mark:
                cell(c,x,pos,28,v,red if mark else blue)
            else:
                line(c,x-10,pos,x+10,pos,rule,1.3)
            if not mark and j:line(c,x,pos+10,x,pos+19,blue,1)
    line(c,m+282,y+11,m+282,y+72)
    label(c,m+296,y+59,"Columns B and E","其中的 B 和 E 两列",zh,True,red,size=8.5)
    label(c,m+296,y+41,"require both 3 and 5.","同时要求 3 和 5。",zh,size=8.5)
    label(c,m+296,y+22,"A, C, D, F retain their labels.","其余四列保留原标签。",zh,size=8.3)


def two_laws(c,w,y,zh=None):
    frame(c,w,y,"One later parity law for each group","每组后续列共用一个奇偶分布",zh)
    for k in range(3):
        xx=m+53+k*65
        line(c,xx,y+27,m+118,y+62,green,1)
    line(c,m+273,y+62,m+273,y+27,blue,1)
    for k in range(3):
        cell(c,m+53+k*65,y+27,49,"d = "+str(k+1),green)
    cell(c,m+118,y+62,89,"e = 1",ink)
    cell(c,m+273,y+62,83,"e = 2, 3, ...",ink)
    cell(c,m+273,y+27,54,"d = 1",blue)
    line(c,m+328,y+12,m+328,y+73)
    label(c,m+342,y+55,"Later depth e","上排为后续列",zh,True,ink,size=8.5)
    label(c,m+342,y+28,"Old depth d","下排为旧行",zh,True,slate,size=8.5)


def ratios(c,w,y,zh=None):
    frame(c,w,y,"One start, all divisors of six","以同一个 m 为起点，取 6 的所有正因子",zh)
    xx=(m+41,m+125,m+209)
    for sign in (-1,1):
        line(c,xx[0],y+43,xx[1],y+43+sign*20,blue,1.2)
        line(c,xx[1],y+43+sign*20,xx[2],y+43,green,1.2)
    for s,x,t in [("m",xx[0],43),("2m",xx[1],63),("3m",xx[1],23),("6m",xx[2],43)]:
        cell(c,x,y+t,49,s,blue if x==xx[0] else green)
    line(c,m+255,y+11,m+255,y+74)
    label(c,m+272,y+57,"Four actual rows","四行都在原系统中",zh,True,ink)
    label(c,m+272,y+38,"The four assigned residues","指定的四个余数",zh)
    label(c,m+272,y+22,"agree modulo four.","在模四下相同。",zh)


def vacancy(c,w,y,zh=None):
    frame(c,w,y,"Equal capacities, one group absent","两层的额度相同，实际只保留一层",zh)
    for j,(depth,value) in enumerate([(4,1),(5,.25)]):
        yy=y+57-j*29
        text(c,m+13,yy-3,"d = "+str(depth),8.7,"B",ink)
        box(c,m+65,yy-7,122,14,white)
        box(c,m+65,yy-7,122*value,14,red if j==0 else green)
        text(c,m+198,yy-3,["1","1/4"][j],8.5,"B",slate)
    line(c,m+232,y+12,m+232,y+73)
    label(c,m+249,y+58,"If only depth five is present","若实际只保留第五层",zh,True,ink,size=8.4)
    label(c,m+249,y+39,"a unit mass earns 1/4.","每单位实际只得到四分之一。",zh,size=8.3)
    label(c,m+249,y+21,"The average rate 5/8 is too high.","按平均值八分之五会多算。",zh,color=red,size=8.3)


def variation(c,w,y,zh=None):
    frame(c,w,y,"Two parents at every deeper test","所有深层的差值都能按奇偶分组",zh,h=98)
    for j in range(2):
        x=m+67+j*112
        col=blue if j==0 else green
        for k in range(2):
            xx=x+(2*k-1)*28
            line(c,x,y+58,xx,y+24,col,1.1)
            cell(c,xx,y+24,42,str(j+2*k),white,col)
        cell(c,x,y+58,66,["P","Q"][j],col)
    line(c,m+243,y+10,m+243,y+72)
    label(c,m+260,y+56,"If the measure is positive","若测度非负且总质量为 1",zh,True,ink,size=8.4)
    label(c,m+260,y+38,"with P = 3/4 and Q = 1/4,","取 P = 3/4 和 Q = 1/4，",zh,size=8.4)
    label(c,m+260,y+20,"the energy bound is 5/8.","每个深层的平方和都不超过 5/8。",zh,color=green,size=8.4)


def signs(c,w,y,zh=None):
    frame(c,w,y,"Four counts, two choices of signs","四个计数，两组符号",zh)
    for j in range(4):
        x=m+45+49*j
        text(c,x,y+61,str(j+1),8.6,"B",slate,"c")
        for t,seq in enumerate(["+++-","+-+-"]):
            line(c,x-15,y+49-t*21,x+15,y+49-t*21,blue if t==0 else green,14)
            text(c,x,y+45.7-t*21,seq[j],10,"B",white,"c")
    line(c,m+229,y+11,m+229,y+73)
    label(c,m+244,y+58,"The first sum is two modulo four.","上排的和在模四下为 2。",zh,True,ink,size=8.5)
    label(c,m+244,y+39,"The lower signs are independent.","下排可以另选符号。",zh,size=8.4)
    label(c,m+244,y+20,"Here the constant is (12 - 4)/2 = 4.","这里的常数等于 4。",zh,color=green,size=8.4)


def reversal(c,w,y,zh=None):
    frame(c,w,y,"The same full loss, two insertion orders","同一份总损失，两种排列顺序",zh)
    for j in range(2):
        col=[blue,green][j]
        y0=y+60-31*j
        for h,start in enumerate([m+70,m+210,m+355]):
            if h<2:
                line(c,start+46,y0,start+94,y0,col,1)
                line(c,start+90,y0+3,start+94,y0,col,1)
                line(c,start+90,y0-3,start+94,y0,col,1)
            label(c,start,y0-3,
              ["Real labels","Trit first" if not j else "Binary first","Both nested"][h],
              ["实际标签","先排 3" if not j else "先排 2","两轴都已对齐"][h],zh,True,col,side="c",size=8.8)


def room(c,w,y,zh=None):
    frame(c,w,y,"Use one bound for two disjoint groups","互不相交的两组共用一个上界",zh)
    width=w-2*m-38
    x=m+19
    for j,(part,col) in enumerate([(.52,blue),(.29,green),(.19,white)]):
        box(c,x,y+43,part*width-2,22,col,1.5)
        label(c,x+part*width/2,y+50,["Subtracted","Incoming","Unused"][j],
              ["已扣除","新传入","仍未分配"][j],zh,True,ink if j==2 else white,side="c",size=8.5)
        x+=part*width
    label(c,m+20,y+19,"Both groups lie inside the old odd avoidance event. Widths are schematic.",
          "两组都在旧奇数行的避开事件中。宽度仅为示意。",zh,size=8.1)
