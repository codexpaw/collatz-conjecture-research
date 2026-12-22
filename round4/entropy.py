"""Shannon entropy of a finite orbit and its compatible projections (bits, low end first)."""
from collections import Counter
from math import fsum, log2
from operator import add, sub, xor

def step(x):
    return x//2 if not x&1 else (3*x+1)//2

def trajectory(x,n):
    a=[]
    for _ in range(n):
        a.append(x)
        x=step(x)
    return a,x

def hb(p):
    if p<=0 or p>=1:return 0.0
    return -p*log2(p)-(1-p)*log2(1-p)

def entropy(weights):
    w=list(weights)
    n=sum(w)
    if not n:return 0.
    return fsum(c/n*log2(n/c) for c in w if c)

def bias(h):
    if h<=0:return 1.
    if h>=1:return 0.
    a,b=0.,1.
    for _ in range(56):
        t=(a+b)/2
        if hb((1-t)/2)>h:a=t
        else:b=t
    return (a+b)/2

def G(s,t):
    return hb((1-bias(s)*bias(t))/2)

def bound(s,t,cap):
    """Main inequality, s=H(X), t=H(Y), cap bounds the conditional bit entropy of X."""
    if s<=1e-13 or cap<=1e-13 or t*cap>=s:return t
    return s/cap*G(cap,cap*t/s)

def ratio(p,r=2):
    return hb((1-abs(2*p-1)**r)/2)/hb(p)

def schedule(n,p):
    """A finite bound at every depth. The maximum of the first-window and pooled estimates."""
    if n<3: return 1.
    best=1.
    for L in range(1,min(n,8*n.bit_length()+2)+1):
        low=0.5+max(0.,abs(p-.5)-(L-1)/n)
        best=min(best,max(hb(low),(n+L-1)*log2(n+L-1)/(n*L)))
    return best

def poly(x,y):return x+y+2*x*y

def tri(x,y):
    # Input-dependent carry. No assumed group law.
    return (x^y)^((x&(y*y))<<1)^((x*y+x*x*y)<<3)

OPS=(add,sub,xor,poly,tri)

def profile(sample,depth):
    """One average conditional entropy per level of the binary trie."""
    old=0.
    levels=[]
    for j in range(1,depth+1):
        hist=Counter(x%2**j for x in sample)
        new=entropy(hist.values())
        levels.append(new-old)
        old=new
    return levels

def check(a,b,depth,op,short=True):
    X=profile(a,depth)
    Y=profile(b,depth)
    values=[op(x,y) for x in a for y in b]
    Z=profile(values,depth)
    p=sum(x&1 for x in a)/len(a)
    cap=schedule(len(a),p) if short else max(X)
    assert max(X)<=cap+1e-10
    s=t=v=0.
    for x,y,z in zip(X,Y,Z):
        assert z+2e-10>=G(x,y)
        s+=x;t+=y;v+=z
        assert v+2e-9>=bound(s,t,cap)
    full=entropy(Counter(values).values())
    assert full+1e-9>=bound(entropy(Counter(a).values()),entropy(Counter(b).values()),cap) if short else True
    return full,len(set(values))

if __name__=='__main__':
    p=1/log2(3)
    for r in (2,3,4,8):
        print('limiting ratio',r,format(ratio(p,r),'.12f'))
    for seed,n in [(27,70),(703,90),(837799,190),(2**200-1,150)]:
        a,x=trajectory(seed,n)
        assert len(set(a))==n
        freq=sum(x&1 for x in a)/n
        print('seed bits, count, odd fraction, cap:',seed.bit_length(),n,round(freq,5),round(schedule(n,freq),5))
        b=[5*i+1 for i in range(n)]
        for op in OPS:
            H,M=check(a,b,14,op)
            print(op.__name__,'H/logN',round(H/log2(n),6),'support',M)
