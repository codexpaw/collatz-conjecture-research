"""Construct integers reaching 1 for prescribed binary words and ternary starting digits."""
from itertools import product
from math import gcd, isqrt, prod
from meetings import shortcut

def complete(w,h,z,extra=0):
    n=len(w);k=w.count('1')
    assert k and 0<=z<3**h and extra>=0
    b=0
    for i,p in enumerate(w):
        b=b*3**int(p)+(int(p)<<i)
    # Lift one ternary digit of the congruence at a time.
    target=b+3**k*z
    s=0 if target%3==1 else 1
    period=2
    for j in range(1,k+h):
        s,= [t for t in (s,s+period,s+2*period) if (pow(2,t,3**(j+1))-target)%3**(j+1)==0]
        period*=3
    while s<=n+b.bit_length()+k*2+1:s+=period
    s+=extra*period
    x=((1<<s)-b)//3**k
    assert x>1 and x%3**h==z
    assert shortcut(x,n)==(1<<(s-n),w)
    return x,s-n

def test():
    count=0
    for n in range(1,8):
        for w in map(''.join,product('01',repeat=n)):
            if '1' not in w:continue
            for z in range(9):
                complete(w,2,z)
                count+=1
    print('binary/ternary convergence certificates',count)
    for n in (6,9,12):
        e=3**n-1
        x=2**n*(2**(e+1)+1)//3**n-1
        assert (2**(e+1)+1)%3**n==0
        # After n odds x_n is exactly 2^(e+1), even. Check raw odd exponent v=1 only up to n-1.
        assert shortcut(x,n)[0]==1<<(e+1)
        print('all-odd shortcut length, seed bits, power exponent at end',n,x.bit_length(),e+1)
    for n in (16,64,128,256,512,1024):
        J=list(range(n-isqrt(n)+1,n+1))
        D=[3**i-2**(i+1) for i in J]
        assert all(d>prod(gcd(d,e) for j,e in zip(J,D) if j!=i) for i,d in zip(J,D))
        print('forced denominators, suffix size',n,len(J))

if __name__=='__main__':test()
