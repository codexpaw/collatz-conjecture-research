"""Exact checks for signed trajectories and minimal zero-sum partitions."""
from fractions import Fraction
from itertools import combinations
from math import gcd
from cost import step, bit


def path(x, end):
    X, K = [x], [0]
    for _ in range(end):
        K.append(K[-1]+bit(X[-1]))
        X.append(step(X[-1]))
    return X, K


def signed(starts, weights, end):
    paths = [path(x, end) for x in starts]
    D = [sum(Fraction(c*X[t], 3**K[t]) for (X,K),c in zip(paths,weights))
         for t in range(end+1)]
    cols = [[(c, K[t+1]) for (X,K),c in zip(paths,weights) if c and bit(X[t])]
            for t in range(end)]
    Q = [sum(Fraction(c, 3**k) for c,k in row) for row in cols]
    for t in range(end):
        assert 2*D[t+1] == D[t]+Q[t]
        assert 3**t % D[t].denominator == 0
    assert 3**end % D[end].denominator == 0
    return D,Q,cols


def minimal_groups(items):
    pool = list(items)
    assert all(v for _,v in pool) and sum(v for _,v in pool)==0
    while pool:
        for k in range(2, len(pool)+1):
            z = next((idx for idx in combinations(range(len(pool)),k)
                      if not sum(pool[i][1] for i in idx)), None)
            if z is not None:
                yield [pool[i] for i in z]
                pool = [p for i,p in enumerate(pool) if i not in z]
                break
        else:
            raise ArithmeticError("nonzero remainder")


def check_cover(starts, weights, a, end):
    D,Q,cols = signed(starts, weights, end)
    if any(not x for x in D[a:]):
        return None
    L = end-a
    items = [(0, 3**end*D[a])]
    for t in range(a,end):
        if Q[t]:
            items.extend((t-a, 2**(t-a)*3**(end-k)*c) for c,k in cols[t])
    items.append((L,-2**L*3**end*D[-1]))
    assert all(Fraction(v).denominator==1 for _,v in items)
    if len(items)>15:
        return None
    groups = list(minimal_groups(items))
    span = sum(g[-1][0]-g[0][0] for g in groups)
    assert span>=L
    for j in range(1,L+1):
        cut = sum(v for t,v in items if t<j)
        assert cut==2**j*3**end*D[a+j] and cut
        assert any(g[0][0]<j<=g[-1][0] for g in groups)
    for group in groups:
        kept = group[:-1]
        assert sum(v for _,v in kept) % (1 << group[-1][0])==0
        for k in range(1,len(kept)+1):
            assert all(sum(v for _,v in part) for part in combinations(kept,k))
    return len(groups),span


def compare(x,y,end):
    assert gcd(x*y,3)==1
    D,Q,_ = signed((x,y),(1,-1),end)
    X,K = path(x,end)
    Y,J = path(y,end)
    dx = {K[i+1]:i for i in range(end) if X[i]&1}
    dy = {J[i+1]:i for i in range(end) if Y[i]&1}
    mismatches = sum(dx.get(i)!=dy.get(i) for i in dx.keys() | dy.keys())
    active = sum(bool(q) for q in Q)
    assert mismatches<=active<=2*mismatches
    for i in range(end+1):
        assert (not D[i]) == (X[i]==Y[i] and K[i]==J[i])
        if i<end:
            assert (not Q[i]) == (not (X[i]&1 or Y[i]&1) or
                                    (X[i]&Y[i]&1==1 and K[i]==J[i]))
            if not D[i]:
                assert not D[i+1]
    return sum((x^y)&1 for x,y in zip(X[:-1],Y[:-1])), mismatches, active, D[-1]==0


if __name__=='__main__':
    print("x y T raw_hamming ordinal_mismatches active counted_merge")
    for x,y in [(1,5),(13, 16),(13,17),(7,11),(-1,-5),(-5,-17),
                (27*3+1,703),(2**51-1, 2**53-1)]:
        print(x,y,128,*compare(x,y,128))
