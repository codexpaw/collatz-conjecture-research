"""Audit the prefix closure construction with integer arithmetic, without factoring."""
from math import gcd, prod
from fractions import Fraction as F
from itertools import product
from gates import advance, rank


def closure(x0,limit):
    x=x0
    p=q=1
    v=r=0
    for i in range(1,limit+1):
        x,j=advance(x)
        p,r,q=3*p,3*r+q,q<<j
        v+=j
        assert q*x==p*x0+r
        d=abs(q-p)
        c=gcd(d,r)
        assert c==gcd(d,abs(x-x0))
        b=d//c
        assert gcd(b,6)==1
        yield (i,x,v,d,b)
        if x in (1,x0):break


def refine(nums):
    # Replace overlapping bases by divisors, carrying their exponent columns.
    n=len(nums)
    B={}
    def add(z,col):
        if z<=1:return
        if z not in B:B[z]=col
        else:B[z]=[a+b for a,b in zip(B[z],col)]
    for i,b in enumerate(nums):
        col=[0]*n;col[i]=1;add(b,col)
    waiting=set(B)
    while waiting:
        a=waiting.pop()
        for b in B:
            if b==a:continue
            g=gcd(a,b)
            if g==1:continue
            u=B.pop(a);v=B.pop(b)
            waiting.discard(b)
            add(a//g,u);add(b//g,v);add(g,[x+y for x,y in zip(u,v)])
            waiting.update(z for z in (a//g,b//g,g) if z>1)
            break
    assert all(prod(a**c[i] for a,c in B.items() if c[i])==b for i,b in enumerate(nums))
    assert all(gcd(a,b)==1 for a in B for b in B if a!=b)
    return B


def audit(nums):
    # A column for a pairwise coprime composite represents all its prime valuations.
    B=refine(nums)
    dim=rank(B.values())
    good=set()
    for c in B.values():
        for i,v in enumerate(c,1):
            if v==0:continue
            if any(t for j,t in enumerate(c,1) if j%i):continue
            if sum(F(t*i**4,j**4) for j,t in enumerate(c,1) if j!=i and t)<v:good.add(i)
    assert len(good)<=dim
    return dim,len(good)


def primitive_check(points):
    # Exact row charges in logs are checked as products, at small size.
    def factor(z):
        b=2
        while b*b<=z:
            t=0
            while z%b==0:z//=b;t+=1
            if t:yield b,t
            b+=1
        if z>1:yield z,1
    M={}
    for i,a in points:
        for p,v in factor(abs(3**i-2**a)):
            M.setdefault(p,{}).update({i:v})
    A=dict(points)
    for p,E in M.items():
        charge=mass=0
        for i,v in E.items():
            g=gcd(i,A[i]);aa=i//g;bb=A[i]//g
            if any((3**(aa*t)-2**(bb*t))%p==0 for t in range(1,g)):continue
            charge+=min(v,sum(w for j,w in E.items() if j%i))
        for h in range(1,max(E.values())+1):
            hits=[i for i,v in E.items() if v>=h]
            if any(i*A[j]!=j*A[i] for i in hits for j in hits):
                mass+=len(hits)
        assert charge<=2*mass


def main():
    for x in [27,703,871,6171,77031,837799,4890328815,2**96-1,1]:
        rows=list(closure(x,350))
        nums=[b for _,_,_,_,b in rows]
        dim,g=audit(nums)
        print('seed',x,'N',len(nums),'rank',dim,'row witnesses',g,
              'peak bits',max(y.bit_length() for _,y,_,_,_ in rows))
    count=0
    for w in product((1,2,3),repeat=8):
        primitive_check([(i,sum(w[:i])) for i in range(1,len(w)+1)])
        count+=1
    print('prime-power charge tests',count)
    for N in (50,100,200):
        # Stress test the lattice argument with liberal reuse of slopes.
        for f in (lambda i:(3**i).bit_length()-1, lambda i:i+i//2,lambda i:i):
            D=[abs(3**i-2**f(i)) for i in range(1,N+1)]
            print("synthetic exponents",N,f(N),audit(D))
    for x in range(3,1000,2):
        B=1
        for i,y,v,d,b in closure(x,25):
            z=b
            while gcd(z,B)>1:z//=gcd(z,B)
            if b>1 and z==1 and B%b:
                print('old primes suffice for new powers, start/index/denominator/previous lcm:',x,i,b,B)
                return
            B=B*b//gcd(B,b)


if __name__=='__main__':main()
