"""Prime-exponent contrast between an actual prefix closure and a forced final v=2."""
from fractions import Fraction
from math import gcd
from gates import advance,rank
from denominators import refine


def rows(start,N):
    x=start
    p=q=1
    r=0
    for i in range(1,N+1):
        y,v=advance(x)
        p,r=3*p,3*r+q
        d=abs((q<<v)-p)
        f=abs(4*q-p)
        a=d//gcd(d,r)
        b=f//gcd(f,r)
        assert (q<<v)*y==p*start+r
        assert gcd(r,d)==gcd(d,abs(y-start))
        assert gcd(r,f)==gcd(f,abs(3*x+1-4*start))
        if v==1:
            assert gcd(d,f)==1 and 3*max(d,f)>=p
            if 4*f>=p:
                assert 3*x+1!=4*start
                assert b*(abs(3*x+1-4*start))*4>=p
            else:
                assert y>start and 4*d>=p and 4*a*(y-start)>=p
        if v==2:assert a==b
        yield i,v,(q<<v).bit_length()-1,a,b
        x,q=y,q<<v


def analyze(start,N):
    data=list(rows(start,N))
    factors=refine([v for *_,a,b in data for v in (a,b)])
    basis=[[c[2*i]-c[2*i+1] for i in range(N)] for c in factors.values()]
    dim=rank(basis)
    nz=sum(any(c[i] for c in basis) for i in range(N))
    active=sum(v!=2 for _,v,*_ in data)
    assert dim<=nz<=active
    witness=set()
    for c in basis:
        for i,v in enumerate(c,1):
            if v==0:continue
            if abs(v)>sum(Fraction(abs(u)*i**4,j**4) for j,u in enumerate(c,1) if j!=i and u):
                witness.add(i)
    assert dim>=len(witness)
    return active,nz,dim,len(witness)


def finite_certificate(start,N):
    # For a prefix containing many v=1 moves, certify a simultaneous independent family
    # by testing pairwise overlaps, not by computing a matrix rank.
    candidates=[(i,t,a,b) for i,v,t,a,b in rows(start,N) if v==1]
    candidates.sort(key=lambda z:z[0]+z[1],reverse=True)
    keep=[]; charges=[]
    for i,t,a,b in candidates:
        cost=[gcd(a*b,c*d) for j,s,c,d in keep]
        for j,(n,s,c,d) in enumerate(keep):
            assert (2**(t+1)-3**i)%(b)==0
            assert cost[j] < 2**(4*(2*abs(n-i)+abs(s-t)+3))
        new=1
        for g in cost:new*=g
        if new>=a*b or any(g*w>=c*d for g,w,(_,_,c,d) in zip(cost,charges,keep)):continue
        keep.append((i,t,a,b))
        charges=[w*g for w,g in zip(charges,cost)]+[new]
    return len(keep)


def main():
    print("seed | N | changed last step | nonzero contrast | exact rank | diagonal-dominance witnesses | gcd witnesses on v=1")
    for x,n in [(1,100),(3,100),(27,41),(27,100),(27,300),(703,62),(6171,96),
                (837799,195),(4890328815,350),(2**96-1,95),(2**96-1,350)]:
        a,b,r,w=analyze(x,n)
        g=finite_certificate(x,n)
        assert g<=r
        print(x,n,a,b,r,w,g)
    assert analyze(27,41)==analyze(27,300)
    for x in range(1,4096,2):
        for _ in rows(x,32):pass
    print('65536 actual and forced closures checked')


if __name__=='__main__':main()
