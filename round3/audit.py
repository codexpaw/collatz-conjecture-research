"""Independent trajectory and rank checks for the review. Positive and signed rational odd seeds."""
from fractions import Fraction as F
from math import gcd
from clocks import refine, rank

def run(x,N=120):
    p=q=1
    r=0
    cols=[]
    active=0
    for i in range(1,N+1):
        t=3*x+1
        v=(t.numerator&-t.numerator).bit_length()-1
        x=t/(2**v)
        p,r=p*3,r*3+q
        d,f=abs((q<<v)-p),abs(4*q-p)
        a,b=d//gcd(d,r),f//gcd(f,r)
        cols.extend((a,b))
        q<<=v
        active+=int(v!=2)
        if x==1:break
    A=refine(cols)
    R=[[c[2*j]-c[2*j+1] for j in range(i)] for c in A.values()]
    nonzero=sum(a!=b for a,b in zip(cols[::2],cols[1::2]))
    return i,active,nonzero,rank(R),x==1

if __name__=='__main__':
    print("seed, steps, v!=2, nonzero, rank, hit")
    expected={27:(41,31,30),31:(39,30,28),41:(40,30,29),703:(62,49,47),
              -1:(40,40,38),-5:(40,20,19),-17:(40,34,32),F(1,5):(40,40,40),
              F(1,7):(40,40,38),2**40-1:(40,40,38)}
    for x,(n,k,z) in expected.items():
        result=run(F(x),120 if x in (27,31,41,703) else 40)
        assert result==(n,k,z,z,x in (27,31,41,703))
        print(x,*result)
    for x in range(3,5000,2):
        n,k,z,d,hit=run(F(x))
        if z>d and hit:
            print('Dependent nonzero rows for a convergent seed:',x,n,k,z,d)
            break
    else:print('No dependency found on tested convergent seeds')
