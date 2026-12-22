"""Hierarchical witnesses. All capacity units are integers."""
from roots import F,law,sub,zs,root_mass,Z
from base import require,fmt
from collections import Counter
N=1024
S=1<<60
D=4
def depth(v):return 1+(v>>10)
def pair(i,j):return (i,j) if i<j else (j,i)
def supply(k,raw,u,q,c,b):
    # old vs old pairs with min depth at least 2
    for d in range(2,D+1):
        g=1<<d
        for i in range(N*(d-1),N*d):
            for t in sub(Z^(i&Z)):
                for j in range(t+N*(d-1 if t>(i&Z)else d),N*(D+1),N):
                    a=q[i]*u[j]*(c-b[j])
                    if d==depth(j):a=(a+q[j]*u[i]*(c-b[i]))//2
                    v=(g*a)//(S*S)
                    if v>0:raw[i,j]=v

class Picker:
    def __init__(self,raw):
        self.raw=raw.copy()
        self.opts=[{}for _ in range(D+1)]
        self.want=[[]for _ in range(D+1)]
        for i,j in self.raw:
            d=depth(i)
            if depth(j)==d:self.want[d].append((i,j))
            else:
                z=self.opts[d]
                z[i]=z.get(i,0)|(1<<j)
                z[j]=z.get(j,0)|(1<<i)
    def remove(self,d,i,j):
        z=self.opts[d]
        z[i]&=~(1<<j);z[j]&=~(1<<i)
    def path(self,d,i,j):
        if d==1:return (i,),()
        z=self.opts[d]
        m=z.get(i,0)&z.get(j,0)
        while m:
            v=m.bit_length()-1
            m^=1<<v
            left=self.path(d-1,i,v)
            if not left:self.remove(d,i,v);continue
            right=self.path(d-1,v,j)
            if not right:self.remove(d,j,v);continue
            return left[0]+right[0],left[1]+right[1]+(pair(i,v),pair(v,j))
    def run(self,d):
        for i,j in sorted(self.want[d],key=lambda e:((e[0]|e[1])&Z).bit_count(),reverse=True):
            while self.raw[i,j]:
                a=self.path(d,i,j)
                if not a:break
                e=Counter(a[1]+((i,j),))
                v=min(self.raw[r]//cnt for r,cnt in e.items())
                if not v:
                    for (h,g),cnt in e.items():
                        if self.raw[h,g]<cnt:self.remove(depth(h),h,g)
                    continue
                for (h,g),cnt in e.items():
                    self.raw[h,g]-=v*cnt
                    if depth(h)!=depth(g)and self.raw[h,g]==0:self.remove(depth(h),h,g)
                yield v,a[0]+(j,)
def check(d,v,line,ledger):
    require(type(v)is int and v>0 and len(line)==1+(1<<(d-1)),"claim shape")
    require(depth(line[0])==depth(line[-1])==d,"closing edge")
    require(line[0]!=line[-1] and not (line[0]&line[-1]&Z),"ineligible endpoints")
    ledger[pair(line[0],line[-1])]+=v
    # A star on each dyadic segment
    for t in range(2,d+1):
        step=1<<(t-2)
        for k in range(0,len(line)-1,step):
            i,j=line[k],line[k+step]
            require(min(depth(i),depth(j))==t and max(depth(i),depth(j))>t,"wrong level")
            require(0<=min(i,j) and max(i,j)<(D+1)*N and not (i&j&Z),"ineligible edge")
            ledger[pair(i,j)]+=v
    vertices=list(dict.fromkeys(line))
    require(len(vertices)>=3,"short circuit")
    return vertices
def circles(raw,b):
    engine=Picker(raw)
    ledger=Counter()
    for d in range(2,D+1):
        costs=Counter();const=0;gain=0;count=0
        for v,line in engine.run(d):
            count+=1
            cc=sorted(check(d,v,line,ledger),key=lambda i:b[i])
            gain+=v
            for a,z in zip(cc,cc[1:]+cc[:1]):
                costs[pair(a,z)]+=v
            const+=v*(2-len(cc))
        for p,t in ledger.items():
            require(0<=t<=raw.get(p,0),"overdraw")
        print('depth',d,'paths',count,'weight',fmt(F(gain,S),False),'cycle edges',len(costs),'loss',fmt(F(-const,2*S)),flush=True)
        # Each parity agreement receives v/2.
        yield d,costs,const
def initial(K,f,c):
    Q=law(K)[0];w=Q[::2][::-1]
    vals=root_mass(K,D)[1:]
    u=[int(v*S)for row in vals for v in row]
    q=[int(v*x*S)for row in vals for x,v in zip(w,row)]
    p=[t[1]*S//(2*10**12)for t in f]
    g=[(2*t[0]-t[1])*S//(2*10**12)for t in f]
    a=int(c*S)
    ba=[min(a,h)for h in zs([p[i]+g[i]for i in range(N)])[::-1]]
    bh=[min(a,h)for h in zs(p)[::-1]]
    b=ba+bh*D
    # This is only a rule for picking the reserves. Their precise effect is
    # included in the final linear loss, whether or not the reserves suffice.
    add=[0]*len(b)
    for j in range(N):
        for i in sub(Z^j):
            if i<j:
                a0=(q[i]*u[j]*(a-b[j])+q[j]*u[i]*(a-b[i]))//(2*S*S)
                add[i]+=a0;add[j]+=a0
            for h in range(j+N,(D+1)*N,N):
                v=q[i]*u[h]*(a-b[h])//(S*S)
                add[i]+=v;add[h]+=v
    temp={}
    supply(K,temp,u,q,a,b)
    for (i,j),v in temp.items():
        add[i]+=v//4;add[j]+=v//4
    for i,v in enumerate(q):
        if v:b[i]=min(a,b[i]+(add[i]*S+v-1)//v)
    require(0<=min(b) and max(b)<=a and min(p+g)>=0,"reserve domain")
    return u,q,b,p,g,w
