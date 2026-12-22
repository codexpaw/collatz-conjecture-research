from collections import Counter, deque
from fractions import Fraction
from itertools import product


def layer(word, c):
    n = len(word)
    t = (word.index(1) + 1) % n
    trits = [0]*n
    trits[t] = 2*c[(t-1) % n] % 3
    for j in range(n-1):
        nxt = (t+1) % n
        trits[nxt] = 2*(3**word[t]*trits[t]+c[t]) % 3
        t = nxt
    ds = [a if a%2 == b%2 else a+3 for a,b in zip(trits,c)]
    num = [c[t]+3**word[t]*ds[t]-2*ds[(t+1) % n] for t in range(n)]
    assert all(u % 6 == 0 for u in num)
    return tuple(u//6 for u in num)


def x0(word, c):
    B=0
    for j,(e,v) in enumerate(zip(word,c)):
        B=3**e*B+2**j*v
    return Fraction(B,2**len(word)-3**sum(word))


def check_layer(word):
    n=len(word)
    A=[range(-1,1+2*e) for e in word]
    C={c:layer(word,c) for c in product(*A)}
    indeg=Counter(C.values())
    queue=deque(c for c in C if not indeg[c])
    removed=set()
    while queue:
        c=queue.popleft()
        removed.add(c)
        s=C[c]
        indeg[s]-=1
        if not indeg[s]:
            queue.append(s)
    D=abs(2**n-3**sum(word))
    neg=tuple(2*e-1 for e in word)
    good=set(C)-removed
    assert len(good)==D+1
    assert {x0(word,c) for c in good}=={Fraction(-j,D) for j in range(D+1)}
    plus=(0,)*n
    for c,s in C.items():
        assert s in C
        assert C[tuple(a-b for a,b in zip(neg,c))]==tuple(a-b for a,b in zip(neg,s))
    for c in good:
        q=x0(word,c).denominator
        s=C[c]
        p=1
        while s!=c:
            s=C[s]
            p+=1
        assert pow(6,p,q)==1%q
        assert all(pow(6,j,q)!=1%q for j in range(1,p))
    # Trace at scale depth one, independent of the digit elimination above.
    trace=0
    for x in range(6):
        current=Counter({x:1})
        for e in word:
            nxt=Counter()
            for u,nways in current.items():
                for j in range(e+1):
                    v=3**e*u//2+j
                    if v<6:
                        nxt[v]+=nways
            current=nxt
        trace+=current[x]
    assert trace==sum(s==plus for s in C.values())
    return len(C)


if __name__=="__main__":
    table=[a+3*b for a,b in product(range(3),range(2))]
    assert table==[0,3,1,4,2,5]
    assert sorted(table)==list(range(6))
    words=[w for n in range(1,6) for w in product(range(2),repeat=n) if any(w)]
    states=sum(map(check_layer,words))
    w=(0,0,1,1,1)
    c=(0,0,1,1,0)
    assert x0(w,c)==12 and x0(w,w)==Fraction(76,5)
    assert layer(w,layer(w,c))==(0,)*5
    s=w
    for j in range(10):
        if s==layer(w,s):
            assert s not in ((0,)*5,tuple(2*e-1 for e in w))
            break
        s=layer(w,s)
    else:
        raise AssertionError("non-vacuum fixed point missing")
    print(f"six-state gate, divisor-order cycles, reflection and trace: {len(words)} words, {states} boundary states")
