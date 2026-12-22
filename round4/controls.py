"""Controls for the hypotheses and the effect of adaptive side information."""
from collections import Counter
from itertools import product
from entropy import trajectory,profile,G,entropy


def realize(w):
    # Lifting on the dyadic side uses the flip proved in Digits.lean.
    a=0
    for j,c in enumerate(w):
        state=trajectory(a,j)[1]
        if state%2!=c:a+=1<<j
    a+=3**len(w)<<len(w)
    assert [x%2 for x in trajectory(a,len(w))[0]]==w
    return a


def debruijn(m):
    used=set()
    def walk(node):
        for b in (0,1):
            e=(node<<1)|b
            if e not in used:
                used.add(e)
                yield from walk(e%(1<<(m-1)))
                yield b
    seq=list(walk(0))[::-1]
    return seq+seq[:m-1]


def control(m):
    w=debruijn(m)
    x=realize(w)
    n=1<<m
    A,y=trajectory(x,n)
    code={v%(1<<m):v>>m for v in A}
    assert len(code)==n and y<x
    def phi(v):
        low=v%n
        return low+n*((v>>m)^code[low])
    assert set(map(phi,A))==set(range(n))
    output={phi(v)^phi(u) for u in A for v in A}
    assert len(output)==n
    return n


def empirical_entropy(seq):return entropy(Counter(seq).values())


def sideinfo():
    count=0
    for x in (1,3,27,63,803,2**30-1):
        for n in (8,14,30):
            A,_=trajectory(x,n)
            pairs=list(product(A,repeat=2))
            for d in (1,4,9):
                levels=profile(A,d)
                lower=sum(G(s,s) for s in levels)
                m=2**d
                for rule in range(4):
                    W=[];Z=[]
                    for a,b in pairs:
                        e=(a^b)>>(d//2)
                        key=[0,e%2,(a+2*b)%5,(a^b)%m][rule]
                        W.append(key)
                        Z.append(((a^b)^key^((a*b*key)<<1))%m)
                    assert empirical_entropy(Z)+empirical_entropy(W)+1e-9>=lower
                    count+=1
    return count


if __name__=='__main__':
    print('de Bruijn controls, output size equals input size:',*[control(m) for m in range(2,9)])
    print('side information checks',sideinfo())
