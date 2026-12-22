"""Aligned displacement closures, universal row witnesses, exact integer minors."""
from math import gcd
from clocks import orbit,refine,rank

def bases(x,N,forced=False):
    data=list(orbit(x,N))
    V=[0]+[q.bit_length()-1 for i,p,q,r,u in data]
    out=[]
    for n,p,q,r,u in data:
        h=n//8
        E=2*h+1+V[n]-V[h]
        D=abs((1<<E)-p)
        # Preserve the displacement while changing the affine slope.
        shifted=r+((1<<E)-q)*x
        B=D//gcd(D,shifted)
        assert B==D//gcd(D,u-x)
        if forced:B=D
        out.append(B)
    return out


def reference(N):return [2*4**i-3**i for i in range(1,N+1)]


def analyze(x,N,y=3):
    A=bases(x,N)
    B=bases(y,N)
    factors=refine(A+B)
    matrix=[[v[n+N]-v[n] for n in range(N)] for v in factors.values()]
    dim=rank(matrix)
    nz=sum(a!=b for a,b in zip(A,B))
    return dim,nz


def split_levels(R,atoms):
    # A prime-power level of the reference is private if no other row reaches it.
    n=len(R)
    private=[[] for i in R]
    U=[1]*n
    for c,v in atoms.items():
        t=max(range(n),key=lambda i:v[i])
        end=v[t]; start=max([v[j] for j in range(n) if j!=t]+[0])
        if end>start:
            private[t].append((c,start+1,end))
            U[t]*=c**(end-start)
    return U,private


def reference_budget(N):
    R=reference(N)
    atoms=refine(R)
    U,private=split_levels(R,atoms)
    # G_i = reference mass which occurs on another date
    G=[v//u for v,u in zip(R,U)]
    # integer-only criterion log2(G_i) <= i/100.
    good=[i for i in range(1,N+1) if G[i-1]**100<=1<<i]
    return len(good),sum(g.bit_length()-1 for g in G),min(good,default=None)


def witness(x,N,y=3):
    A=bases(x,N)
    B=bases(y,N)
    data=refine(B+A)
    # Only prime powers of the *reduced numerator* B/gcd(A,B).
    # A witness is a prime power separating one row from every other row.
    winners={}
    certified=[1]*N
    for c,v in data.items():
        u=v[:N]
        k=max(range(N),key=u.__getitem__)
        second=max([e for j,e in enumerate(u) if j!=k]+[0])
        certified[k]*=c**(u[k]-second)
        w=[v[i]-v[i+N] for i in range(N)]
        j=max(range(N),key=w.__getitem__)
        if w[j]>max([e for i,e in enumerate(w) if i!=j]+[0]):
            winners[j]=(c,w[j])
    # Composite powers suffice because atoms in the common basis are coprime.
    Z=[b//gcd(a,b) for a,b in zip(A,B)]
    for i,(c,k) in winners.items():
        assert all((z%c**k==0)==(j==i) for j,z in enumerate(Z))
    strong=[i for i in range(N) if certified[i]**2>A[i]*B[i]]
    assert all(i in winners for i in strong)
    return len(strong),len(winners)


def main():
    print('N | reference dates with loss <= n/100 | sum floor(log2 loss) | first good')
    for N in (64,128,256,512):
        print(N,*reference_budget(N))
    print('x | y | N | ordinary rank | nonzero rows | dominance witnesses | positive identity size')
    for x,y,N in [(3,3,80),(5,3,80),(27,3,41),(27,3,200),(27,3,400),(27,3,500),
                  (27,5,500),(837799,3,195),(4890328815,3,350),(2**300-1,3,298)]:
        print(x,y,N,*analyze(x,N,y),*witness(x,N,y))
    assert analyze(27,500)[0]==analyze(27,400)[0]
    for x in [3,5,7,11,27]:
        t=next(n for n,p,q,r,y in orbit(x,100) if y==1)
        a=bases(x,8*t+100)
        assert all(a[i-1]==r//gcd(r,x-1) for i,r in enumerate(reference(len(a)),1) if i>=8*t)
    print('Convergent tails and affine displacement formula passed.')


if __name__=='__main__':main()
