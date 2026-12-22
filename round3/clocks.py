"""Exact rational ranks and dominance witnesses for shifted prefix denominators."""
from math import gcd
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'directions'))
from denominators import refine
from gates import advance, rank


def orbit(x,N,force=None):
    assert x%2 and x>0
    p=q=1
    r=0
    for i in range(1,N+1):
        if force is None:
            y,v=advance(x)
        else:
            v=force(i)
            y=1  # This branch tests raw affine words only.
        p,r,q=p*3,r*3+q,q<<v
        yield (i,p,q,r,y)
        x=y


def denom(seq,shift=0,raw=False):
    assert shift>=0
    out=[]
    for _,p,q,r,y in seq:
        d=abs((q<<shift)-p)
        out.append(d if raw else d//gcd(d,r))
    return out


def compare(A,B):
    """Rows are v(B_i)-v(A_i). A column for a coprime atom suffices."""
    n=len(A)
    assert len(B)==n
    atoms=refine(A+B)
    dim=rank([[e[n+i]-e[i] for i in range(n)] for e in atoms.values()])
    # Assign each prime to the row with largest B exponent.
    own=[1]*n
    private=[False]*n
    for z,e in atoms.items():
        u=e[n:]
        k=max(range(n),key=lambda i:u[i])
        own[k]*=z**u[k]
        if u[k]>max(max(e[:n]),max((a for j,a in enumerate(u) if j!=k),default=0)):
            private[k]=True
    # own > (B/own)*A yields strict row diagonal dominance in weighted columns.
    certified=[i for i in range(n) if own[i]**2>A[i]*B[i]]
    assert max(len(certified),sum(private))<=dim
    return dim,len(certified),sum(private)


def tests():
    print('N | seed | shifts x,y | exact rank | certified by dominance | signed identity size')
    for x,N in [(5,80),(27,41),(27,200),(837799,195),(4890328815,300),(2**300-1,298)]:
        seq=list(orbit(x,N)); ref=list(orbit(3,N))
        assert all(q==2*4**i for i,p,q,r,y in ref if i>=2)
        assert all(abs((q<<s)-p)//B==gcd(abs((q<<s)-p),abs(y-(x<<s)))
                   for s in (0,1,2) for (i,p,q,r,y),B in zip(seq,denom(seq,s)))
        assert all(b==2*4**i-3**i for i,b in enumerate(denom(ref),1) if i>=2)
        print(N,x,0,0,*compare(denom(seq),denom(ref)))
        if seq[-1][-1]==1:
            final=next(i for i,_,_,_,y in seq if y==1)
            offset=seq[-1][2].bit_length()-1-2*N
            s,t=max(0,1-offset),max(0,offset-1)
            a,b=denom(seq,s),denom(ref,t)
            bound=(x<<s)-1
            bound*= (3<<t)-1
            for j in range(max(final,2)-1,N):
                g=gcd(a[j],b[j])
                assert bound%(a[j]//g)==bound%(b[j]//g)==0
            print(N,x,s,t,*compare(a,b),'hit',final)
    print('Control. Arbitrary exponent lists compared with the same reference, no additive intercept:')
    for name,v in [('all one',lambda i:1),('periodic',lambda i:1+i%2),
                   ('mixed',lambda i:1+int(i%7 in (1,3,4)))]:
        seq=list(orbit(3,180,v))
        print(name,*compare(denom(seq,raw=True),denom(orbit(3,180),raw=True)))


def paired():
    print('Repeated pair. blocks | raw contrasts rank x,y | number of matching endpoint closures')
    for k in [10,40,100,160]:
        x=2*8**k-5
        X=list(orbit(x,2*k));Y=list(orbit(x-2,2*k))
        def old(seq):
            fake=[d//gcd(d,r) for (i,p,q,r,y),q0 in zip(seq,[1]+[a[2] for a in seq[:-1]])
                  for d in [abs(4*q0-p)]]
            return compare(fake,denom(seq))[0]
        for j in range(k):
            i,p,q,r,t=X[2*j+1]
            u,pp,qq,s,z=Y[2*j+1]
            assert p==pp and q==qq and t-z==2
            assert r==5*(p-q) and s==7*(p-q)
        for j in range(k):
            i,p,q,r,t=X[2*j]
            assert r==15*9**j-14*8**j and q==2*8**j
            assert gcd(abs(p-q),r)==gcd(abs(p-2*q),r)==1
        print(k,old(X),old(Y),sum(a==b for a,b in zip(denom(X)[1::2],denom(Y)[1::2])))


if __name__=='__main__':
    paired()
    tests()
