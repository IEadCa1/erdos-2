"""Reduction to a single quadratic form on the first bits."""
from circuit import initial,circles,supply,D,N,S,Z,sub,F,root_mass,law,fmt,require,pair
from collections import Counter
def family(K,gap,base,lower,table,depths=(1,2,3,4)):
    Q=law(K)[0][-1]
    c,eta,exponent=(F(855,1000),F(878,1000),4) if K==12900 else (F(843,1000),F(871,1000),6)
    require(0<c<=1-base/Q and 1-lower<=eta<=2*c,'incorrect constants')
    require(len(table)==N and all(0<=t[1]<=2*t[0] for t in table),'invalid demand')
    a=int(c*S)
    u,q,b,p,g,w=initial(K,table,c)
    n=N*(D+1)
    require(abs(F(sum(q),S)-(law(K)[0][-2]-Q))<F(n,S),"old normalization")
    # q was rounded down once. The balance coefficients get one additional rounding.
    z=[int(eta*x)for x in q]+[int(w[i]*t[i])for t in [p,g]for i in range(N)]
    cap=eta*Q+2*gap-F(sum(z[n:]),S)+F(2*(n+2*N),S)
    require(cap>=0,'negative balance bound')
    def add(i,j,h):
        if h:
            require(i<j and 0<h<S,'edge')
            edges[i,j]+=h
    edges=Counter()
    for i in range(N):
        for j in sub(Z^i):
            if i<j:add(i,j,(q[i]*u[j]*(a-b[j])+q[j]*u[i]*(a-b[i]))//(4*S*S))
            for k in range(j+N,n,N):
                add(i,k,q[i]*u[k]*(a-b[k])//(2*S*S))
            add(i,n+N+j,q[i]*g[j]//(2*S))
            for k in range(i,n,N):add(k,n+j,q[k]*p[j]//(2*S))
    const=0
    def pack():
        used=[q[i]*b[i]//S for i in range(n)]
        ed=[]
        for (i,j),v in edges.items():
            used[i]-=2*v
            if j<n:used[j]-=2*v
            ed.append((i,j,v))
        return ed,z,cap,used,exponent,F(const,2*S)
    if 1 in depths:yield 1,pack()
    if max(depths)==1:return
    raw={}
    supply(K,raw,u,q,a,b)
    for d,cycles,t in circles(raw,b):
        for (i,j),wgt in cycles.items():
            add(i,j,wgt//8)
        const+=t
        if d in depths:yield d,pack()
        if d>=max(depths):return

def verify(data,D,file):
    ed,z,cap,used,exponent,const=data
    n=len(z)
    require(len(D)==n and all(type(d)is int and 0<d<S for d in D),'positive diagonal')
    with file.open('w',encoding='ascii')as f:
        print(n,len(ed),exponent,file=f)
        print(*D,file=f)
        print(*z,file=f)
        for i,j,h in ed:print(i,j,h,file=f)
    loss=sum(max(0,-x-d)for x,d in zip(used,D))
    f0=2*sum(h for i,j,h in ed)
    savings=F(f0-sum(D)-loss,S)+const-cap**2/(1<<exponent)
    print('constant',fmt(F(f0,S)+const,False),'diagonal',fmt(F(sum(D),S)),'mass charge',fmt(F(loss,S)))
    print('imbalance ceiling',fmt(cap),'rank term',fmt(cap**2/(1<<exponent)))
    print('credit lower, pending PSD',fmt(savings,False),flush=True)
    return savings
