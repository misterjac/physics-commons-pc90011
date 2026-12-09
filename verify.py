"""Finite exact checks for the support walk, light cone and Haar moment factors."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, factorial


def weight(x):
    return bin(x).count('1')


@lru_cache(maxsize=None)
def layer(mask,length,start):
    outputs={mask:Q(1)}
    for j in range(start,length-1,2):
        pair=3<<j
        if not (mask&pair):
            continue
        after={}
        for m,v in outputs.items():
            base=m&~pair
            for pattern,prob in [(1,Q(1,5)),(2,Q(1,5)),(3,Q(3,5))]:
                after[base|(pattern<<j)]=v*prob
        outputs=after
    return outputs


@lru_cache(maxsize=None)
def step(mask,length):
    out=defaultdict(Q)
    for mid,p in layer(mask,length,0).items():
        for end,q in layer(mid,length,1).items():
            out[end]+=p*q
    assert sum(out.values())==1 and ((0 in out)==(mask==0))
    return dict(out)


def transfer(length,depth,p):
    # Initially exactly one nonidentity I/Z coefficient per nonempty support.
    ds={mask:Q(1) for mask in range(1,2**length)}
    lam=1-2*p/3
    for _ in range(depth):
        new=defaultdict(Q)
        for mask,v in ds.items():
            for end,prob in step(mask,length).items():
                new[end]+=prob*v*lam**weight(end)
        ds=new
    return sum(ds.values())


def cone(length):
    h=length//2
    H=sum((Q(1,4*j+1) for j in range(1,h+1)),Q(0))
    count=0
    for initial in range(1,2**length):
        area={initial:0}
        for _ in range(length):
            new={}
            for mask,acc in area.items():
                for end in step(mask,length):
                    value=acc+weight(end)
                    new[end]=min(new.get(end,value),value)
            area=new
        for end,total in area.items():
            assert total>=length-2*h+H*(weight(initial)+weight(end))
            count+=1
    return count


def moment(rank,s):
    # Direct integration of x^s times the Beta(rank,4-rank) density by expansion.
    k=3-rank
    integral=sum(Q((-1)**j*comb(k,j),s+rank+j) for j in range(k+1))
    return Q(4,rank)*6*integral/(factorial(rank-1)*factorial(3-rank))


def main():
    types=Counter((int(a!=0),int(b!=0)) for a,b in product(range(4),repeat=2) if a or b)
    assert sorted(types.values())==[3,3,9]
    p=Q(1,2)
    for k in range(1,7):
        survive=sum((1-p)**sum(a!=3 for a in word) for word in product((1,2,3),repeat=k))/3**k
        assert survive==(1-2*p/3)**k
    count=sum(cone(L) for L in (2,4,6))
    for s in (2,3,4,5,8,11):
        assert moment(1,s)==Q(24,(s+1)*(s+2)*(s+3))
        assert moment(2,s)==Q(12,(s+2)*(s+3))
    assert p*(1-p)*(Q(1,3)+Q(1,4))+p*p/2*(Q(1,2)+Q(1,3)+Q(1,4))==Q(9,32)
    print(f'{count} endpoint pairs passed the minimum-area check over all support paths')
    print('Exact Haar block integrals: both ranks at six moment orders')
    print('Half-rate list-size coefficient: 9/32 nats')
    for L,depth in [(2,2),(4,4),(6,6)]:
        excess=transfer(L,depth,p)
        print(f'L={L}, depth={depth}: E[2^L Tr(rho_bar^2)-1] = {float(excess):.10f}')


if __name__=='__main__':
    main()
