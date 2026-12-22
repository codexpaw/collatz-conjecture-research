"""Exact finite checks on the shortcut clock. No random search and no convergence cutoff."""
from collections import defaultdict
from math import gcd
from itertools import product
from fractions import Fraction as F
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'directions'))
from pairs import shortcut,step

def words(n):
    # k = number of odd departures, b = intercept, a = parity-cylinder residue
    rows=[(0,0,0,True)]
    for j in range(n):
        nxt=[]
        for k,b,a,safe in rows:
            x=(3**k*a+b)>>j
            for p in (0,1):
                ap=a+((p^(x&1))<<j)
                nxt.append((k+p,3**p*b+(p<<j),ap,safe and 3**(k+p)>2**(j+1)))
        rows=nxt
    return rows

def symmetric(n):
    rows=words(n)
    best={}
    for k,b,a,safe in rows:
        key=k,b%3**k
        best[key]=max(b,best.get(key,-1))
    climb=survive=0
    for k,b,a,safe in rows:
        if not safe: continue
        climb+=1
        win=best[k,b%3**k]
        if b==win:survive+=1
        else:
            shift=(win-b)//3**k
            assert 0<shift<1<<n
            x=a+(1<<n)
            assert shortcut(x,n)[0]==shortcut(x-shift,n)[0]
    return climb,survive

def independent(n):
    # Brute force all co-arrivals in two periods. A shift is <2^n by the intercept bound.
    best={}
    count=0
    for x in range(1,2**(n+1)):
        z,w=shortcut(x,n)
        key=z,w.count('1')
        if x>=2**n and all(3**w[:i].count('1')>2**i for i in range(1,n+1)):
            count+=int(key not in best)
        best[key]=x
    return count

def all_clocks(t,J):
    # Finite time test for every inverse word up to length J. Count ternary classes exactly.
    candidates=[(m,r,b) for m in range(J+1) for r,b,a,safe in words(m)]
    mass=0
    mod=3**J
    survives=0
    for k,R,a,safe in words(t):
        if not safe:continue
        excluded=set()
        for m,r,b in candidates:
            d=3**r*2**t-3**k*2**m
            if d<0 or (d==0 and b<=R):continue
            # Solve 2^m(3^k x+R) = 2^t b modulo 3^r for x.
            rhs=(2**t*b-2**m*R)
            g=3**min(k,r)
            if rhs%g:continue
            q=3**r//g
            a0=(rhs//g)*pow(2**m*3**k//g,-1,q)%q
            excluded.update(range(a0,mod,q))
            if len(excluded)==mod:break
        survives+=int(len(excluded)<mod)
        mass+=mod-len(excluded)
    return survives,F(mass,(1<<t)*mod)

def real_check(t,J):
    # Entire joint residue system, using just the actual inverse operation.
    period=(1<<t)*3**J
    accepted=set()
    for a in range(period):
        x=period*(4**(t+J+3))+a
        z=shortcut(x,t)[0]
        S={z}
        small=z<x
        for _ in range(J):
            S={2*w for w in S}|{(2*w-1)//3 for w in S if w%3==2}
            small|=min(S)<x
        if not small:accepted.add(a)
    return len({a%(1<<t) for a in accepted}),F(len(accepted),period)

def spacing():
    checks=0
    for n in range(1,14):
        groups=defaultdict(list)
        for k,b,a,safe in words(n):
            assert (3**k*a+b)%2**n==0
            groups[k,b%3**k].append(b)
        for (k,c),B in groups.items():
            B.sort()
            assert all(b-a>=3**k for a,b in zip(B,B[1:]))
            assert (len(B)-1)*3**k<=B[-1]-B[0]
            checks+=len(B)-1
    print('same-target consecutive spacing checks',checks)

def holding():
    # At a disagreement the odd-count walk moves by +1 or -1.
    # At each time the next agreement run has length v2(X-Y).
    checks=0
    for x in range(30,600):
        for shift in range(1,20):
            a,b=x,x-shift
            for _ in range(12):
                if a==b:break
                d=abs(a-b)
                ell=(d&-d).bit_length()-1
                u,v=shortcut(a,ell+1)[1],shortcut(b,ell+1)[1]
                assert u[:-1]==v[:-1] and u[-1]!=v[-1]
                a,b=step(a),step(b)
                checks+=1
    print('agreement lengths',checks)
    s=0
    for d in range(1,1100):
        v=((3**d-1)&-(3**d-1)).bit_length()-1
        assert v==(1 if d%2 else 1+(d&-d).bit_length())
        s+=v
        assert 2*s<=5*d

def laps():
    for x,L in [(1,2),(-1,1),(-5,3),(-17,11)]:
        for r in (1,2,3,5):
            y,w=shortcut(x,L*r)
            assert x==y
            p,q=3**w.count('1'),2**len(w)
            R=0
            for i,t in enumerate(w):
                R=3**int(t)*R+(int(t)<<i)
            assert R==(q-p)*x
            assert gcd(gcd(p*abs(x),q*abs(x)),R)==abs(x)
    print('primitive cycle triples checked')

if __name__=='__main__':
    print('n, strict ascent, no earlier smaller same-time same-weight source')
    for n in range(1,19):
        a,b=symmetric(n)
        if n<=12:assert b==independent(n)
        print(n,a,b)
    print('t J, number of binary prefixes with at least one ternary lift, joint density')
    for j in range(1,11):
        v=all_clocks(j,j)
        if j<=6:assert v==real_check(j,j)
        print(j,j,*v)
    for t,j in [(2,5),(4,6),(5,6)]:
        assert all_clocks(t,j)==real_check(t,j)
    spacing()
    holding()
    laps()
