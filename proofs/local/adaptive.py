"""Small exact demonstrations of a distortion depending on marked load."""
from fractions import Fraction as F
from itertools import product


def check(flag):
    if not flag:
        raise ArithmeticError("adaptive comparison check failed")


def split_example():
    # Prior projected axes have 2 and 3 branches. No row uses both
    # of the later primes. Arbitrary labels are allowed on every axis.
    plans=[(37,13,43),(41,14,48)]
    fixed=adaptive=F(0)
    for p,n,m in plans:
        b=F(n,p)
        h=F(m,p)
        def original(c):
            return sum(max(0,1+c*(x+y-1))*r*s
                       for x,r in [(0,F(1,2)),(b,F(1,2))]
                       for y,s in [(0,F(2,3)),(h,F(1,3))])
        corner=1/(1-b)
        # The only interior break in c is 1/(1-b).
        check(1<corner<p and h>1)
        check(original(1)>original(corner)<original(p))
        value=original(corner)
        variable=h*(1+corner)/6
        # Direct verification of the upper bound for all possible splits
        # of the n marked labels. The ternary average of y is always h/3.
        for i in range(n+1):
            actual=F(m,6)*(F(1,p-i)+F(1,p-n+i))
            check(actual<=variable)
        # A realization over a fixed earlier fibre, with pairwise different
        # original moduli. Lift by distinct powers of a fourth prime.
        print("At",p,"fixed",value,"adaptive",variable)
        fixed+=value
        adaptive+=variable
    lifts=[q*p*5**e for p,n,m in plans for q,z in [(2,n),(3,m)]
           for e in range(4,4+z)]
    check(len(lifts)==len(set(lifts))==118 and min(lifts)>=10001)
    check(fixed==F(1313,1296)>1>F(644677,655344)==adaptive)
    print("Two-layer projected prices",fixed,"and",adaptive,
          "distinct lifts",len(lifts))


def shape_test():
    # The continuation is quadratic, with constant depth after the first
    # hit. Include the reciprocal-to-affine join and C>p.
    p=3
    grid=[F(i,20) for i in (0,1,2,3,5,7,9,10,11,14,18,25,40)]
    def price(x,y,t,z):
        c=1/(F(9,10)-x) if x<=F(1,2) else F(5,2)+F(25,4)*(x-F(1,2))
        a=x+y
        v=t*t
        B=((t+z)**2-v)/p
        delta=1-1/c
        old=max(c*max(F(0),a-delta)+B/(1-min(a,delta)),1+c*(a+B-1))
        simplified=B/(1-a) if a<delta and a+B<1 else 1+c*(a+B-1)
        check(old==simplified)
        return v+old+max(F(0),c/p-1)*v
    values={i:price(*(grid[j] for j in i)) for i in product(range(len(grid)),repeat=4)}
    def inc(i,d):
        return i[:d]+(i[d]+1,)+i[d+1:]
    def slope(i,d):
        return (values[inc(i,d)]-values[i])/(grid[i[d]+1]-grid[i[d]])
    for i in values:
        for d in range(4):
            if i[d]+1==len(grid):continue
            v=slope(i,d)
            check(v>=0)
            for k in range(d,4):
                j=inc(i,k)
                if j in values and j[d]+1<len(grid):
                    check(v<=slope(j,d))
    print("Monotonicity and increasing differences on",len(values),"rational grid points")



def hinge_mixture(points,values):
    """Recover a probability mixture of fixed hinges by slope differences.

    Points start at 0 and end at 1. Values are from an increasing convex
    function taking 0 to 0 and 1 to 1. Use integers or fractions as inputs.
    """
    check(len(points)==len(values) and len(points)>=2)
    check(points[0]==values[0]==0 and points[-1]==values[-1]==1)
    is_rational=lambda x:isinstance(x,(int,F))
    check(all(is_rational(x) for x in points+values))
    answer=[]
    old=F(0)
    for x,y,f,g in zip(points,points[1:],values,values[1:]):
        check(y>x)
        slope=F(g-f,y-x)
        check(slope>=old)
        if slope>old:answer.append((1/F(1-x),(1-x)*(slope-old)))
        old=slope
    check(sum(mass for c,mass in answer)==1)
    return answer


def mixture_test():
    grid=[F(i,40) for i in range(41)]
    def price(c,a):return max(0,1+c*(a-1))
    def rate(c,a):return 1/(1-min(a,1-1/c))
    # Include examples with C(1)>p. Only the lower auxiliary kernels
    # would be used in that case, never a negative transition probability.
    curves=[lambda a,q=F(i,5):q+q*q*a/2 for i in range(5,45)]
    for j in range(5,35):
        d=F(1,10)
        split=F(j,40)
        h=1/(1-d-split)
        curves.append(lambda a,d=d,z=split,b=h:1/(1-d-a) if a<=z else b+b*b*(a-z))
    for C in curves:
        values=[price(C(a),a) for a in grid]
        law=hinge_mixture(grid,values)
        check(sum(c*w for c,w in law)<=C(F(1)))
        for a in grid+[F(47,40),F(2),F(11)]:
            paid=sum(w*price(c,a) for c,w in law)
            flow=sum(w*rate(c,a) for c,w in law)
            check(paid<=price(C(a),a) and flow<=rate(C(a),a))
            if a<1:check(paid==price(C(a),a) and flow==rate(C(a),a))
    print(len(curves),"finite mixtures checked at 44 rational loads per control")


if __name__=="__main__":
    split_example()
    shape_test()
    mixture_test()
