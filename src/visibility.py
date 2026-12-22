"""Joint height and residue constraint. Logarithm comparisons use rationals."""
from fractions import Fraction as Q
from bounds import logs, F
from trace import odd_step
from collections import Counter


def cost(d):
    # Largest h with (3/2)^h < 2^(d-1), computed without logarithms.
    lo,hi=0,2*d
    while lo+1<hi:
        h=(lo+hi)//2
        if 3**h < 2**(h+d-1): lo=h
        else: hi=h
    assert 3**lo < 2**(lo+d-1) and 3**hi > 2**(hi+d-1)
    return lo


def phi_upper(u):
    return (1+u)*logs(1+u)[1]-u*logs(u)[0] if u else 0


def thresholds():
    a=Q(5116201,1000000)
    target=logs(3)[0]/a
    u=Q(5456835,10**8)
    assert phi_upper(u)<target
    for d in (2,6,18,54,162):
        K=cost(d)
        assert K==(d-1)*1000//585
        p=K*u/(1+K*u)
        rate=target-phi_upper(Q(1,4*K))
        print('mod',3*d,'hidden unit cost',K,'zero-rate limit >=',
              p*10000//1,'basis points; rate if p<=20% >=',
              max(0,int(rate*100000//1)),'/100000 nats per step')
    assert target-phi_upper(Q(1,32))>Q(7469,10**5)


def check_runs():
    # Construct return excursions using the exact inverse start class.
    # Large odd starts are chosen to have the first g*d+1 valuation at return.
    # Rather than relying on existence heuristics, force the entire word.
    from trace import bit_seed
    tested=Counter()
    for d in (2,6,18,54,162):
        for g in range(1,16):
            # h rises by v=1, then one fall by v=d*g+1.
            # Set band minimum to the smaller of the two endpoints.
            h=cost(d*g)
            assert 2**(h+d*g) < 3**(h+1)
            assert 4*3**(h+1) < 3*2**(h+d*g+1)
            word=[1]*h+[d*g+1]
            x=bit_seed(word)+(1 << (sum(word)+74))
            values=[x]
            for v in word:
                x,a=odd_step(x)
                assert a==v
                values.append(x)
            m=x
            assert m<values[0]<2*m and all(y>=2*m for y in values[1:-1])
            assert h>=cost(d)*g
            if g==1: assert h==cost(d)
            assert m>=F and max(values[0],x)<2*m
            # Cut at every low, including possible lows near the start.
            start=0
            for i,y in enumerate(values[1:],1):
                if y>=2*m:continue
                G=sum((v-1)//d for v in word[start:i])
                assert cost(d)*G<=i-start-1
                tested[d]+=1
                start=i
            assert start==len(word)
    print('sharp consecutive-low constructions:',dict(tested))
    for x0 in range(3,20001,2):
        x=x0
        for _ in range(16):
            if x==1: break
            y,v=odd_step(x)
            for d in (2,3,6,18):
                j=(v-1)//d
                assert 2*(y+1)<=3*(x+1)
                if j: assert (2 << (d*j))*y < 3*(x+1)
            x=y
    print('shifted inequalities checked for 10000 odd starts')


def check_entropy():
    # A finite model of the endpoint code. Each distinct word gets equal mass.
    from itertools import product
    for k in range(1,6):
        for d in (2,6):
            rows=list(product(range(1,6),repeat=k))
            for rowset in (rows,rows[::3],rows[1::7]):
                if not rowset:continue
                B=len(rowset)
                A=len({tuple((v-1)%d for v in w) for w in rowset})
                G=sum((v-1)//d for w in rowset for v in w)
                u=Q(G,k*B)
                if not u:
                    assert B<=A
                    continue
                z=u/(1+u)
                assert B**B*z**G*(1-z)**(k*B)<=A**B
    print('finite distinct-word AM-GM checks passed')


if __name__=='__main__':
    thresholds()
    check_runs()
    check_entropy()
