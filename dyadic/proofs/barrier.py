"""A feasible fractional model at 10001. It is not an integer cover."""
from base import require,fmt
from roots import root_mass,law,zs,F
def barrier(K,Mlo,table):
    require(K==10001,"study only")
    Q,_=law(K)
    w=Q[::2][::-1]
    a=root_mass(K,1)
    u=[p+q for p,q in zip(*a[1:])]
    cap=[v*r for v,r in zip(u,w)]
    all_prior=zs(cap)[::-1]
    x=[v*(r-c)for v,r,c in zip(u,w,all_prior)]
    require(min(x)>=0 and sum(cap)==Q[-2]-Q[-1],"old masses")
    h=sum(cap)-sum(x)
    survival=Q[:]
    survival[-1]+=h
    require(all(survival[k^(1<<j)]>=survival[k]for k in range(2048)
                for j in range(11)if k>>j&1),"monotone survivals")
    disjoint=zs(x)[::-1]
    deletions=[r-survival[2047-2*t]for t,r in enumerate(w)]
    require(all(d>=y for d,y in zip(deletions,disjoint)),"deletion bound")
    net=sum(F(row[0],10**12)*(w[j]-deletions[j])for j,row in enumerate(table))
    cost=(1-F(1296,10000))*survival[-1]
    require(Mlo>=F(1296,10000)and net>cost,"fractional separation")
    print("Fractional relaxation only")
    print("Old deficit upper",fmt(h),"required upper",fmt(cost))
    print("Net future supply lower",fmt(net),"surplus lower",fmt(net-cost,False))
    return net-cost
