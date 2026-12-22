"""Prove the numerical margins with rational endpoints. No floating-point decisions."""
from fractions import Fraction as Q

def ln(x):
    x=Q(x)
    assert x>0
    z=(x-1)/(x+1)
    terms=88
    a=sum(2*z**i/i for i in range(1,2*terms,2))
    err=2*abs(z)**(2*terms+1)/((2*terms+1)*(1-z*z))
    return a-err,a+err

def H(p):
    a,b=ln(p); c,d=ln(1-p)
    return -p*b-(1-p)*d,-p*a-(1-p)*c

def ratio(p,r=2):
    a,b=H(p)
    c,d=H((1-(2*p-1)**r)/2)
    return c/b,d/a

def prove():
    l,L=ln(2);g,G=ln(3)
    lo,hi=l/G,L/g
    assert lo>Q(6309297,10000000) and hi<Q(6309298,10000000)
    assert Q(1,1)/l<Q(3,2) and G<2*l and g>1
    p=Q(6308,10000)
    assert H(p)[0]>Q(9,10)*L
    assert ratio(p)[0]>Q(1049,1000)
    assert ratio(Q(3,5))[0]>Q(1028,1000)
    assert H(Q(3,5))[0]>Q(9,10)*L
    alpha0=Q(630929753571457,10**15)
    alpha1=alpha0+Q(1,10**15)
    assert alpha0<lo<hi<alpha1
    for r,R in [(2,1049107673653),(3,1052436022940),(4,1052664070968)]:
        low=ratio(alpha0,r)[0];high=ratio(alpha1,r)[1]
        assert Q(R,10**12)<low<high<Q(R+1,10**12)
        print('ratio',r,'floor times 10^12 =',R)
    # L=ceil(2 log2 s), H_i <= (1+L/s) log2(s+L)/L, for s>=2^20.
    # (2 log2 s + 1)/s <= 41/2^20. log2(s+L) <= log2 s + 1.
    assert (1+Q(41,2**20))*Q(21,40)<Q(9,10)
    # log_3 x0 <= D in a low block, D=ceil(N^(3/5)), s>=N/2, N>=2^40.
    # ln s <= log_2 s, ln 3>1. Both log2(s)/s and 1/s decrease.
    err=Q(1+20,3*2**20)+Q(41,2**20)
    assert lo-err>p
    assert lo-err-2*(Q(1,2**16)+Q(1,2**40))>p
    # Net decline if the entropy certificate is small.
    assert (Q(3,5)+Q(41,2**20))*G/l-1+Q(21,2*2**20)<-Q(48,1000)
    # high block and weighted loss
    assert (Q(6,5)-Q(1,40)-Q(1049,1000))*40>Q(1049,1000)*Q(3,2)
    assert (Q(6,5)-Q(1,40)+1)/2>Q(1049,1000)
    print('all rational bounds proved')

if __name__=='__main__':prove()
