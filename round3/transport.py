"""Finite independent tests for the two prefix-replacement estimates, entirely rational."""
from fractions import Fraction as F
from meetings import words, shortcut


def validate(N=7):
    # p=2/3 tests the unconditioned case. Bounds on the critical harmonic function are analytic.
    p,q=F(2,3),F(1,3)
    T=[]
    for t in range(N+1):
        T.append([(k,b,a,F(3**k,2**t),F(b,3**k),p**k*q**(t-k))
                  for k,b,a,ok in words(t) if ok])
    hits=[0,0]
    groups=0
    counts={}
    for n,rows in enumerate(T):
        for k,B,a,g,c,P in rows:
            w=shortcut(a,n)[1]
            assert c<=N
            for m,competitors in enumerate(T):
                for r,b,base,G,C,Q in competitors:
                    if G<g:continue
                    s=max(0,r-k)
                    # Test the ternary condition by explicitly varying the initial state.
                    legal=[z for z in range(3**s) if
                           ((3**k*z+B)*2**m-b*2**n)%3**r==0]
                    if not legal:continue
                    assert len(legal)==1
                    z,=legal
                    key=(n,a,m,base)
                    counts[key]=(s,z,G/g,(G/g)*C-c)
                    if r<=k:
                        hits[0]+=1
                        j=0 if r==k else w.index('1')+1
                        while w[:j].count('1')<k-r:j+=1
                        d=n-j-m
                        assert d>=0
                        ga=F(3**(k-r),2**j)
                        bv=0
                        for i,bit in enumerate(w[j:]):
                            bv=bv*3**int(bit)+(int(bit)<<i)
                        assert (bv-2**d*b)%3**r==0
                        assert F(bv,3**r)<=N*ga and 2**d==ga*G/g
                        assert P/Q==p**(k-r)*q**(j-k+r+d)
                    else:
                        hits[1]+=1
                        assert (2**m*B-2**n*b)%3**k==0
                        assert P/(Q*3**s)==F(1,3**s)*p**(-s)*q**(s+n-m)
                        assert F(2)**(m-n)<=3**s
    # Every simultaneous choice injects into the next clocks, with unchanged comparison.
    for (n,a,m,base),v in counts.items():
        if n==N or m==N:continue
        for a1 in (a,a+2**n):
            if not all(3**shortcut(a1,j)[1].count('1')>2**j for j in range(1,n+2)):continue
            b1=[b for b in (base,base+2**m) if shortcut(b,m)[0]%2==shortcut(a1,n)[0]%2]
            assert len(b1)==1 and counts[n+1,a1,m+1,b1[0]]==v
            groups+=1
    print('replacement tests r<=k, r>k, extensions:',*hits,groups)
    assert min(*hits,groups)>0

if __name__=='__main__':validate(9)
