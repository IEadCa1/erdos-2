"""Direct checks of the two-prime interpolation on the product modulo twelve."""
from itertools import product
from base import require

def run():
    factors=(2,3,4,6,12)
    q=12
    n=0
    tests=0
    # One available column per factor. Negative labels denote absent columns.
    nested=[[int(x%v==0)for v in factors]for x in range(q)]
    total=[sum(r)for r in nested]
    for labels in product(*(range(-1,v)for v in factors)):
        n+=1
        row=[[int(t>=0 and x%v==t)for v,t in zip(factors,labels)]for x in range(q)]
        weights=[sum(r)for r in row]
        for length in (4,5):
            # Use the actual maximum captured by a single word.
            best=max(sum(r[:length])for r in row)
            block=[sum(r[:length])for r in nested]
            outside=sum(q//v for v in factors[length:])
            for cut in range(1,11,2):
                # Loads scaled by two, and then by a further four for lambda.
                pos=sum(max(0,2*v-cut)for v in weights)
                active=sum(int(2*v>cut)for v in weights)
                full=sum(max(0,2*v-cut)for v in total)
                require(pos<=full,'nested comparison')
                require(pos<=(2*best-cut)*active+2*outside,'active-set line')
                for a in range(1,5):
                    candidate=sum(max(0,4*(2*v-cut)+2*a*(best-z))
                                  for v,z in zip(total,block))
                    require(4*pos<=candidate,'interpolation')
                    tests+=1
    print(n,'configurations,',tests,'mixed interpolation checks passed')

if __name__=='__main__':run()
