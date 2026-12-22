"""Countermodels and exact-rational stress tests for the hypotheses."""
from fractions import Fraction as F
from itertools import product
from slices import coefficients, det
from trace import odd_step


def step(x, eps=1):
    x=F(x)
    assert x.numerator%2 and x.denominator%2
    z=3*x+eps
    v=0
    while z.numerator%2==0:
        z/=2
        v+=1
    assert (2**v)*((2**v-3)*z-eps)==3*((2**v-3)*x-eps)
    return z,v


def orbit(x,eps=1):
    A=[]
    while x not in A:
        A.append(x)
        x,_=step(x,eps)
        assert len(A)<100
    j=A.index(x)
    return A[:j],A[j:]


def rational_check():
    for seed in (-1,-5,-17):
        tail,loop=orbit(seed)
        assert not tail
        assert orbit(-seed,-1)==([],
                                 [-x for x in loop])
        print('signed odd cycle:',','.join(map(str,loop)))
    assert orbit(F(1,5))==([],[F(1,5)])
    assert orbit(F(1,7))==([F(1,7)],[F(5,7),F(11,7)])
    # A positive rational cycle has a unique root once its word is fixed.
    count=outside=0
    maxden=0
    for L in range(1,9):
        for w in product((1,2,3),repeat=L):
            P,R,Q=coefficients(w)
            if Q<=P: continue
            x0=F(R,Q-P)
            x=x0
            for v in w:
                x,a=step(x)
                assert v==a
            assert x==x0
            count+=1
            if x0.denominator>1:outside+=1
            maxden=max(maxden,x0.denominator)
    print('positive rational words:',count,'nonintegral:',outside,'largest denominator:',maxden)
    # Two rational odd starts with the same valuation, their endpoints
    # are closer than 2*3, the integer spacing for a one-step word.
    a,b=F(1,5),F(17,5)
    assert step(a)[1]==step(b)[1]==3
    assert (step(b)[0]-step(a)[0])==F(6,5)
    assert 5*(step(b)[0]-step(a)[0])==6


def mersenne():
    for m in (2,3,7,31,127,521,4096,16384):
        x=2**m-1
        for i in range(m-1):
            y,v=odd_step(x)
            assert v==1 and 2*(y+1)==3*(x+1)
            x=y
        assert x==2*3**(m-1)-1 and odd_step(x)[1]>=2
        assert det(1,1,coefficients((1,)*(m-1)))==0
        print('Mersenne bits',m,'forced v=1 transitions',m-1)


if __name__=='__main__':
    rational_check()
    mersenne()
