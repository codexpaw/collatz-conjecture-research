"""Independent finite tests for bit entropy, the clock cost and the large-height argument."""
from collections import Counter
from fractions import Fraction as Q
from math import log2, fsum
from itertools import product
from entropy import step, trajectory, entropy, hb, profile, OPS, G, schedule, bound, check, ratio


def shortcut(x):
    return x/2 if x.numerator%2==0 else (3*x+1)/2


def clock(seed,N,d):
    x=Q(seed)
    states=[]
    for _ in range(2*N):
        states.append(x.numerator*pow(x.denominator,-1,1<<d)%(1<<d))
        x=shortcut(x)
    X=states[:N]
    pairs=list(product(range(N),repeat=2))
    Z=[states[i+j] for i,j in pairs]
    E=[states[i]^states[j]^z for (i,j),z in zip(pairs,Z)]
    hX=entropy(Counter(X).values())
    hZ=entropy(Counter(Z).values())
    hE=entropy(Counter(E).values())
    h=profile(X,d)
    p=sum(x%2 for x in X)/N
    a=schedule(N,p)
    assert max(h)<=a+1e-9
    cost=sum(G(t,t) for t in h)-hZ
    assert hE+1e-9>=cost
    assert cost+hZ+1e-9>=bound(hX,hX,a)
    return hX,hZ,hE,cost


def every_word():
    # All possible finite parity windows. Examine every admissible subsegment.
    count=0
    for x in range(1,2**11+1):
        a,_=trajectory(x,11)
        for n in [3,5,8]:
            seq=a[:n]
            L=12-n
            h=profile(seq,L)
            for j,v in enumerate(h):
                # Entropy of bit j, conditioned on earlier departure parities.
                hist=[tuple(t%2 for t in a[k:k+j+1]) for k in range(n)]
                e=entropy(Counter(hist).values())-entropy(Counter(t[:-1] for t in hist).values())
                assert abs(e-v)<1e-10
                for w in range(1,j+2):
                    assert n*v <= (n+w-1)/w*log2(n+w-1)+1e-10
                count+=1
    print('pooled entropy / parity checks',count)


def families():
    # Every permitted pair of local bits (opposite children through each argument).
    for op in OPS:
        for j in range(7):
            t=1<<j
            for x in range(t):
                for y in range(t):
                    assert (op(x+t,y)-op(x,y))%(2*t)==t
                    assert (op(x,y+t)-op(x,y))%(2*t)==t
    print('compatible operations verified through 7 digits')
    for n in range(3,11):
        d=3**n
        for a in range(d,d+30):
            X,_=trajectory(a,n)
            sums=Counter(x-y for x in X for y in X if x!=y)
            assert len(sums)==n*(n-1) and max(sums.values())==1
    print('distinct nonzero ordered differences: 240 blocks')


def entropy_tests():
    # Grid checks supplement the analytic proof, including asymmetric input sizes.
    count=0
    for j in range(1,21):
        a=j/20
        for k in range(1,18):
            x=a*k/17
            for l in range(21):
                y=l/20
                assert G(x,y)+1e-10>=bound(x,y,a)
                count+=1
    print('radial inequality grid',count)
    for x,n in ((27,40),(703,70),(1,31),(2**120-1,80)):
        X,_=trajectory(x,n)
        for m in (1,5,n,2*n):
            for op in OPS:check(X,[2*j**2+1 for j in range(m)],10,op)
    print('unequal inputs and repeated states passed')
    # Equilibrium finite-prefix biased Bernoulli example, realized by positive integers.
    for d in (3,5,8):
        p=Q(2,3)
        weights={}
        for x in range(1<<d):
            path,_=trajectory(x+(1<<d),d)
            word=sum((a&1)<<i for i,a in enumerate(path))
            k=word.bit_count()
            weights[word]=p**k*(1-p)**(d-k)
        assert len(weights)==1<<d and sum(weights.values())==1
        masses=Counter()
        for x,y in product(weights,repeat=2):masses[x^y]+=weights[x]*weights[y]
        r=entropy(masses.values())/entropy(weights.values())
        assert abs(r-ratio(2/3))<1e-11
        print('biased law on actual positive prefix classes',d,'ratio',round(r,10))


if __name__=='__main__':
    every_word()
    families()
    entropy_tests()
    print('clock: seed N bits H(X) H(Z) H(raw XOR error) lower bound on any selector')
    for x,n,d in [(1,64,4),(3,64,12),(3,512,12),(27,64,16),(-1,12,8),(-5,30,8),
                  (-17,55,10),(Q(1,5),40,12),(Q(1,7),36,12),(2**40-1,36,70)]:
        print(x,n,d,*[round(v,6) for v in clock(x,n,d)])
