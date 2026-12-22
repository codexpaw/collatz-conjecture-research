"""Exact arithmetic for the folded height count, without any runtime dependencies."""
from math import comb
from functools import lru_cache

F = 2**71

def log_bounds(base, bits):
    # ln((b+1)/(b-1)) = 2 sum b^(-2k-1)/(2k+1)
    scale = 1 << bits
    tot, p, k = 0,base,0
    while p < scale*4:
        tot += 2*scale//(p*(2*k+1))
        p *= base*base
        k += 1
    return tot,tot+k+1

def convergents(ceiling=3**4096):
    bits = 2*ceiling.bit_length()+256
    l,u = log_bounds(3,bits)
    s,t = log_bounds(5,bits)
    assert 3*l > 2*(1<<bits)
    # alpha = 1 + ln(3/2)/ln2. Rational bracket, identical partial quotients.
    a,b,c,d = u+s,u,l+t,l
    q0,q = 1,0
    while True:
        k=a//b
        assert k == c//d
        Q=k*q+q0
        if q: yield q,Q
        if Q>ceiling: return
        q0,q=q,Q
        a,b,c,d=b,a-k*b,d,c-k*d
        assert b and d

def least_n(w,cf):
    M=max(F,3**(w-2))
    for q,Q in cf:
        n=max(q,2*M//(q+Q)+1)
        if n<Q:return n
    raise ValueError(w)

@lru_cache(maxsize=None)
def B(w,r):
    tot=0
    for s in range(r+1):
        L=w-s-1
        C=(585*L+999)//1000
        tot+=(s+1)*((3**s+1)//2)*(L+1)*comb(C+r-s-1,r-s)
    return tot

def best(w,n):
    total = score = 0
    for r in range(w-1):
        total += B(w,r)
        if total>=n: break
        score+=n-total
    return score,w*n

from fractions import Fraction as Q
from itertools import product
from math import prod


def logs(x):
    """Rational enclosure of ln(x) by scaling to [1,2] and atanh."""
    x=Q(x)
    t=0
    while x<1: x*=2; t-=1
    while x>=2: x/=2; t+=1
    def series(y):
        s=(y-1)/(y+1)
        lo=sum(2*s**j/j for j in range(1,61,2))
        return lo, lo+2*s**61/(61*(1-s*s))
    a,b=series(x)
    c,d=series(Q(2))
    return a+min(t*c,t*d),b+max(t*c,t*d)


def tail(a,K,z,p,w):
    # Need ln(8w/(1-z)/(1-3z)^2)+(ln K+2ln3)/a < w*rate
    c=Q(585,1000)
    rate=logs(3)[0]/a+c*logs(1-z)[0]+p*logs(z)[0]
    cost=logs(8*w/(1-z)/(1-3*z)**2)[1]+(logs(K)[1]+2*logs(3)[1])/a
    assert w*rate>max(1,cost)
    assert p<Q(1,2) and 0<z<Q(1,3) and z**(w//2)<Q(1,2)
    print('tail a,K,z,p,w:',a,K,z,p,w,'margin >',int(1000*(w*rate-cost))/1000)


def test_decode():
    total=0
    for bits in product((0,1), repeat=9):
        C=[0]
        for bit in bits:C.append(C[-1]+bit)
        def extend(D):
            nonlocal total
            i=len(D)
            if i<len(C):
                for x in range(D[-1],C[i]+1):
                    extend(D+[x])
            elif D[-1]==C[-1]:
                message=[d for d,c in zip(D,C) if d<c]
                j=0
                rec=[]
                for c in C:
                    if j<len(message) and message[j]<c:
                        rec.append(message[j]);j+=1
                    else: rec.append(c)
                assert rec==D and j==len(message)
                total+=1
        extend([0])
    print('height decoding checks:',total)


def main():
    assert logs(3)[1]/logs(2)[0]+Q(1,2*F)<Q(1585,1000)
    assert Q(133,10)*Q(46057,100000)<logs(3*256)[0]
    assert logs(Q(4,3))[0]>Q(1,6)
    cf=list(convergents())
    assert cf[-1][1]>3**4096
    assert all(q>=10**10 or (Qn-1)*(q+Qn)<2*F for q,Qn in cf if Qn<=10**10)
    for q,Qn in cf:
        n=max(q, 2*F//(q+Qn)+1)
        if n<Qn:
            assert n>=10**10
            assert (q+Qn)**10<2**10*n**11
    print('bracketed continued-fraction intervals:',len(cf))
    # Any d<=199 is far from a rational rotation tie.
    assert all((q+Qn)*200 < F for q,Qn in cf if q<=199)
    records=[]
    for w in range(46,200):
        n=least_n(w,cf)
        assert n<3**4096
        a,b=best(w,n)
        assert 5*a>b
        records.append((Q(a,b),w,n))
    value,w,n=min(records)
    print('finite widths: 46..199, minimum at',w,'n floor',n,'bound >',int(10**7*value)/10**7)
    tail(Q(21,10),1,Q(1,4),Q(1,5),200)
    tail(Q(143,10),256,Q(28,1000),Q(164,10000),8192)
    tail(Q(5055,1000),2,Q(1,10),Q(669,10000),8192)
    a,z,p=Q(5116201,1000000),Q(102,1000),Q(6649,100000)
    assert logs(3)[0]/a+Q(585,1000)*logs(1-z)[0]+p*logs(z)[0]>0
    print('asymptotic coefficient >',p)
    test_decode()


if __name__=='__main__':
    main()
