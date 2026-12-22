"""Construction of the weighted parity comparison, using integers only."""
from roots import root_mass,sub,zs,Z,F,law
from base import require,fmt
from pathlib import Path
UNIT=1<<60
N=1024

def graph(K,gap,base,lower,table,alternate=False,screen=False):
    # gap is an upper bound on J + tail - Q. base majorizes J_odd + tail.
    Q=law(K)[0]
    c,eta,exponent=(F(855,1000),F(878,1000),4) if K==12900 else (F(843,1000),F(871,1000),6)
    if alternate:c=F(851,1000)
    if screen:c=F(838,1000)
    require(0<c<=1-base/Q[-1] and 1-lower<=eta<=2*c,"certificate constants")
    require(len(table)==N and all(t[1]<=2*t[0] for t in table),"demands")
    U=root_mass(K,1)
    w=Q[::2][::-1]
    S=UNIT
    def floor(v):return int(v*S)
    A,H=([floor(v)for v in z]for z in U[1:])
    x,y=([floor(v*r)for v,r in zip(z,w)]for z in U[1:])
    p=[t[1]*S//(2*10**12)for t in table]
    g=[(2*t[0]-t[1])*S//(2*10**12)for t in table]
    mu=[int(((p[i]+g[i])*w[i]))for i in range(N)]
    z=[int(eta*w[i]*U[j][i]*S)for j in (1,2)for i in range(N)]
    z+=[int(w[i]*t[i])for t in [p,g]for i in range(N)]
    cap=eta*Q[-1]+2*gap-F(sum(mu),S)+F(4*N,S)
    require(cap>=0,'negative balance bound')
    a=floor(c)
    ba=[min(a,h)for h in zs([p[i]+g[i]for i in range(N)])[::-1]]
    bh=[min(a,h)for h in zs(p)[::-1]]
    used=[x[i]*ba[i]//S for i in range(N)]+[y[i]*bh[i]//S for i in range(N)]
    # C_ij = C_ji = (same-parity price)/4 for unordered edges
    ed=[]
    def edge(i,j,h):
        if h:
            require(i<j and 0<h<S,"bad edge")
            ed.append((i,j,h))
            used[i]-=2*h
            if j<2*N:used[j]-=2*h
    for i in range(N):
        for j in sub(Z^i):
            if i<j:
                edge(i,j,(x[i]*A[j]*(a-ba[j])+x[j]*A[i]*(a-ba[i]))//(4*S*S))
            edge(i,N+j,x[i]*H[j]*(a-bh[j])//(2*S*S))
            edge(i,2*N+j,x[i]*p[j]//(2*S))
            edge(i,3*N+j,x[i]*g[j]//(2*S))
            edge(N+i,2*N+j,y[i]*p[j]//(2*S))
    return ed,z,cap,used,exponent

def certificate(data,D,file):
    ed,z,cap,used,exponent=data
    n=4*N
    require(len(D)==n and all(type(d)is int and 0<d<UNIT for d in D),'positive diagonal')
    with file.open('w',encoding='ascii')as f:
        print(n,len(ed),exponent,file=f)
        print(*D,file=f)
        print(*z,file=f)
        for i,j,h in ed:print(i,j,h,file=f)
    loss=sum(max(0,-x-d)for x,d in zip(used,D))
    f0=2*sum(h for i,j,h in ed)
    savings=F(f0-sum(D)-loss,UNIT)-cap**2/(1<<exponent)
    print('constant',fmt(F(f0,UNIT),False),'diagonal',fmt(F(sum(D),UNIT)),'mass charge',fmt(F(loss,UNIT)))
    print('imbalance ceiling',fmt(cap),'rank term',fmt(cap**2/(1<<exponent)))
    print('credit lower, pending PSD',fmt(savings,False))
    return savings

