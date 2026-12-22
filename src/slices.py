"""Transport affine factors on odd trajectories. No factorization is needed."""
from itertools import product, combinations
from math import gcd, prod
from collections import Counter
from trace import odd_step, bit_seed


def form(s):
    # s=0 denotes x, the others have the fixed point 1/(2^s-3)
    return (1,0) if not s else (2**s-3,-1)


def val(x,s):
    a,b=form(s)
    return a*x+b


def prime_free(x):
    assert x
    x=abs(x)
    for p in (2,3):
        while x%p == 0: x//=p
    return x


def coefficients(word):
    P=Q=1
    R=0
    for v in word:
        P,R,Q=3*P,3*R+Q,Q<<v
    return P,R,Q


def det(s,t,block):
    a,b=form(s)
    c,d=form(t)
    P,R,Q=block
    return a*(c*R+d*Q)-b*c*P


def analyze(word, labels=(0,1,2), x=None):
    # Pick only the first vertex of each chain of forced identities.
    n=len(word)+1
    reps=[(i,s) for i in range(n) for s in labels if i==0 or word[i-1]!=s]
    B={(i,j):coefficients(word[i:j]) for i in range(n) for j in range(i,n)}
    row={p:1 for p in reps}
    for (i,s),(j,t) in combinations(reps,2):
        a=abs(det(s,t,B[i,j]))
        assert a
        row[i,s]*=a
        row[j,t]*=a
    if x is None: return row
    states=[x]
    for v in word:
        y,vv=odd_step(states[-1])
        assert v==vv
        states.append(y)
    raw={(i,s):abs(val(states[i],s)) for i,s in reps}
    core={p:prime_free(u) for p,u in raw.items()}
    for (i,s),(j,t) in combinations(reps,2):
        assert det(s,t,B[i,j])%gcd(raw[i,s],raw[j,t])==0
    if all(raw[p]>row[p] for p in reps):
        # For each prime only the index of the largest valuation
        # can lose a private prime power on removal of that prime.
        lost=[p for p in reps if core[p]<=prod(gcd(core[p],core[q]) for q in reps if p!=q)]
        assert len(lost)<=2
    return row


def peak_certificate(k, labels=(0,1,2)):
    # Bound a whole k-edge window ending at a record by checking all words.
    # For an endpoint H and H >= 2^(k+1), x_i+1 >= (2/3)^(k-i)*(H+1).
    # Prefix product gives 2^V <= (3+1/min x)^k < 2*3^k.
    maxsum=(3**k).bit_length()
    # min x >= H/2^k. Thus (min x-1)>rowmax if H>=2^k*(rowmax+2).
    worst=0
    count=0
    minrank=10**9
    for w in product(range(1,maxsum-k+2), repeat=k):
        if sum(w)>maxsum: continue
        # Every suffix has multiplier asymptotically >=1 at a peak.
        # Check exact necessity via the affine constant at H>=2^71.
        if any((Q-P)*2**71>R for P,R,Q in
               (coefficients(w[i:]) for i in range(k))):continue
        row=analyze(w,labels)
        count+=1
        worst=max(worst,max(row.values()))
        minrank=min(minrank,len(row))
    assert count and k<=12 and 2**(2*k)<2**71
    return count,minrank,(worst+2)<<k


def check():
    counts=Counter()
    for k in range(1,6):
        for w in product(range(1,5),repeat=k):
            x=bit_seed(w)+(1 << (sum(w)+1024))
            states=[x]
            for a in w:
                y,b=odd_step(states[-1])
                assert a==b and (1<<a)*val(y,a)==3*val(states[-1],a)
                assert prime_free(val(y,a))==prime_free(val(states[-1],a))
                states.append(y)
            block=coefficients(w)
            for s,t in product(range(6),repeat=2):
                D=det(s,t,block)
                assert (D==0)==(s==t==w[0] and all(v==s for v in w))
                assert D%gcd(val(x,s),val(states[-1],t))==0
                counts['determinants']+=1
            analyze(w,x=x)
            counts['windows']+=1
    print(dict(counts))
    for k in range(1,9):
        count,rank,H=peak_certificate(k)
        print(f'k={k} words={count} raw_rank>={rank} threshold_bits={(H-1).bit_length()}')
    print('Example 27, first five odd steps')
    x=27
    for _ in range(5):
        y,v=odd_step(x)
        print(x,'v',v,'->',y,'transport',val(x,v),val(y,v),
              'core',prime_free(val(x,v)))
        x=y


if __name__=='__main__':
    check()
