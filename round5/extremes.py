"""Check equality in the uniform clock capacity bound for all short binary words."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import log2
from cost import solve, rational_power, table, bits, orbit


def maximum(n):
    return Fraction(n**(2*n*n), (2*n-1)**(2*n-1) * 2**((n-1)*(n-2)))


def criterion(w,n,d):
    if w[1]==w[0]:
        return False
    L = next((i for i in range(2,len(w)) if w[i]!=w[1]),len(w))
    return 2*n-1 <= L <= d+2


def gap(n,ones):
    def term(p):
        return -p*log2(p) if p else 0.
    p = ones/n
    distr = [(1-p)**2,2*p*(1-p),p*p]
    g = sum(map(term,distr))-max(term(z)+term(1-z) for z in distr)
    return g - (2*n-1)/n**2*log2(3)


def audit(n,d):
    bound = maximum(n)
    upper = (log2(bound.numerator)-log2(bound.denominator))/n**2
    count = good = 0
    # Complementing every bit flips R and relabels U. Fix bit zero.
    for tail in product([0,1], repeat=2*n-3+d):
        w = (0,)+tail
        a = [sum(w[i+j]<<j for j in range(d)) for i in range(2*n-1)]
        h = Counter((a[i],a[j],a[i+j]) for i in range(n) for j in range(n))
        q = solve(h,d)
        r = rational_power(q)
        assert r<=bound and (r==bound)==criterion(w,n,d), (w,r)
        assert upper-bits(q)+1e-10 >= gap(n,sum(w[:n]))
        if r==bound:
            assert q[-1]==1+n*(n-1)//2
            good += 1
        count += 1
    return count,good


def seed(n):
    x = (4**n-1)//3
    d = 2*n-2
    q = solve(table(x,n,d,False),d)
    assert q==solve(table(x,n,d,True),d)
    assert rational_power(q)==maximum(n)
    assert rational_power(solve(table(x,n,d-1,True),d-1))<maximum(n)
    assert orbit(x,2*n+1)[-1]==1
    assert q[-1]==n*(n-1)//2+1
    print(n, x.bit_length(),d,f"{bits(q):.9f}",q[-1])


def ascent(n):
    k = 2*n-2
    a = 3**(k-1)
    m,rest = divmod(2**a+1,3**k)
    assert rest==0 and m%2
    x = 2*((1<<k)*m-1)
    y = orbit(x,k+2)[-1]
    assert y==2**a
    q = solve(table(x,n,k-1,True),k-1)
    assert rational_power(q)==maximum(n)
    print("long odd run, N / steps to a power of two / exponent",n,k+1,a)


if __name__=='__main__':
    for n in (4,5):
        for d in range(2*n-4,2*n-1):
            print("complement representatives, N / d / tested / equal",n,d,*audit(n,d))
    print("N seed_bits depth C_max rules")
    for n in (4,5,8,16,32,64,128):
        seed(n)
    for n in (4,5,6):
        ascent(n)
