"""Cross-check the finite combinatorics with exhaustive and independent computations."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import log2, prod
from random import Random
from cost import bits, orbit, rational_power, solve, table
from separation import check_cover, compare, path, signed

rng = Random(553721)


def clique(hist, d):
    # Two rows conflict exactly when an output flip differs before their inputs split,
    # including the bit on which the split occurs.
    a = list(hist)
    def incompatible(p,q):
        x,y,z = p
        r,s,t = q
        diff = (x^r)|(y^s)
        out = (x^y^z^r^s^t)
        return ((out&-out).bit_length() or d+1) <= min(d,(diff&-diff).bit_length() or d)
    for k in range(len(a),0,-1):
        for sub in combinations(a,k):
            if all(incompatible(u,v) for u,v in combinations(sub,2)):
                return k


def check_messages(hist):
    # At d=2 enumerate all 2^5 deterministic response tables. Compute an
    # attaining joint law and compare its MI by exact exponentiation.
    n = sum(hist.values())
    p = Counter()
    a = defaultdict(Counter)
    for (x,y,z),f in hist.items():
        r = x^y^z
        p[r&1] += f
        a[r&1,(x&1)+2*(y&1)][r>>1] += f
    ref = {}
    for w in product(range(2),repeat=5):
        v = F(p[w[0]],n)
        for u in range(4):
            b = a[w[0],u]
            v *= F(b[w[1+u]],sum(b.values())) if b else F(1,2)
        if v:
            ref[w] = v
    assert sum(ref.values()) == 1
    marg = Counter()
    exp = F(1)
    for (x,y,z),f in hist.items():
        r = x^y^z
        u = (x&1)+2*(y&1)
        valid = [w for w in ref if (w[0],w[1+u])==(r&1,r>>1)]
        prob = sum(ref[w] for w in valid)
        for w in valid:
            marg[w] += F(f,n)*ref[w]/prob
        exp /= prob**f
    assert marg == ref
    assert exp == rational_power(solve(hist,2))


def rolled(w,d):
    return [sum(v<<k for k,v in enumerate(w[i:i+d])) for i in range(len(w)-d+1)]


def check_row(w):
    d = len(w)//2
    a = rolled(w,d)
    hist = Counter((a[i],a[1],a[i+1]) for i in range(d))
    q = solve(hist,d)
    joint = Counter((a[i]&1,(a[i]^a[i+1])&1) for i in range(d))
    s = Counter()
    for (b,r),f in joint.items():
        s[r] += f
    cnt = Counter(a[:d])
    # H(X,Z) - H(bit0,R0) + H(R0).
    full = Counter((a[i],a[i+1]) for i in range(d))
    def power(h):
        return F(d**d,prod(k**k for k in h.values()))
    assert rational_power(q) == power(full)*power(s)/power(joint)
    if len(cnt)==d:
        assert q[2] == sum(max(joint[0,r],joint[1,r]) for r in s)


def check_period(template,n,L,tail):
    p = len(template)
    d = L
    w = [template[i%p] for i in range(L)]+[1-template[L%p]]+tail
    a = rolled(w,d)
    h = Counter((a[i],a[j],a[i+j]) for i in range(1,n+1) for j in range(1,n+1))
    ans = solve(h,d)
    assert bits(ans)+1e-9 >= 2*log2(n/p)-1
    assert ans[2] >= ((n+p-1)//p)*(((n+p-1)//p)+1)//2
    if p==1:
        assert ans[2]==n*(n+1)//2
        assert rational_power(ans)==F(n**(2*n*n),2**(n*(n-1)))


def check_signed():
    count = nontrivial = 0
    for r in (2,3,4):
        for _ in range(330):
            x = [rng.randint(-200,200) for _ in range(r)]
            c = [rng.choice([-3,-2,-1,1,2,3]) for _ in range(r)]
            a = rng.randrange(1,5)
            result = check_cover(x,c,a,a+rng.randint(1,7))
            if result:
                count += 1
                nontrivial += result[0]>1
    assert nontrivial
    print("eligible cut partitions, multiple groups",count,nontrivial)
    units = [x for x in range(-34,35) if x%3]
    for x,y in combinations(units,2):
        compare(x,y,52)
    print("signed unit pairs",len(units)*(len(units)-1)//2)


def check_after_first_odd():
    # Once the first odd departure has passed, the state is a unit mod 3.
    for x in range(-15,16):
        for y in range(-15,16):
            H = (2+abs(x)+abs(y)).bit_length()
            X,K = path(x,30)
            Y,J = path(y,30)
            D,_,_ = signed([x,y],[1,-1],30)
            for i in range(H,31):
                assert (not x or X[i]%3) and (not y or Y[i]%3)
                assert (not D[i]) == (X[i]==Y[i] and K[i]==J[i])
    print("all integer pairs including multiples of three and zero",31**2)


def main():
    for _ in range(250):
        h = Counter({tuple(rng.randrange(4) for _ in range(3)): rng.randrange(1,6)
                     for _ in range(rng.randint(2,11))})
        check_messages(h)
        assert solve(h,2)[2]==clique(h,2)
    print("weighted 2-bit tables, exact MI and maximum clique",250)
    for m in range(1,8):
        for w in product((0,1), repeat=2*m):
            check_row(w)
    print("one-step binary words",sum(4**m for m in range(1,8)))
    num = 0
    for p in range(1,6):
        for template in product(range(2),repeat=p):
            for n in (3,6,9,16,23):
                check_period(template,n,2*n+rng.randrange(7),
                             [rng.randrange(2) for _ in range(2*n)])
                num += 1
    print("periodic prefixes with arbitrary tails",num)
    for x in range(-24,45):
        for n in (4,6,11,21):
            d = max(1,max(abs(v) for v in orbit(x,2*n)).bit_length()+1)
            a = solve(table(x,n,d,True),d)
            b = solve(table(x,n,d,False),d)
            assert a==b
            assert (1<<d)>max(abs(v) for v in orbit(x,2*n))
    print("signed orbit tables, parity vs binary",69*4)
    check_signed()
    check_after_first_odd()


if __name__=='__main__':
    main()
