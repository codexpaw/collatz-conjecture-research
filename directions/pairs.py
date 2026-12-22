"""Exact comparison of two offset starts on the shortcut clock."""
from itertools import product
from math import gcd

def go(state,p):
    # b*y=a*x+c with gcd(a,b)=1 and a,b powers of 3
    a,b,c=state
    q=(p+c)%2
    m,n=a*3**q,b*3**p
    v=3**(p+q)*c+n*q-m*p
    g=gcd(m,n)
    assert v%(2*g)==0
    return (m//g,n//g,v//(2*g)),q

def read(state,w):
    out=''
    for p in w:
        state,q=go(state,int(p));out+=str(q)
    return state,out

def intercept(w):
    s=0
    for i,p in enumerate(w):s=s*3**int(p)+(int(p)<<i)
    return s

def step(x):
    return (3*x+1)//2 if x%2 else x//2

def shortcut(x,N):
    w=''
    for _ in range(N):
        w+=str(x%2)
        x=step(x)
    return x,w

def check():
    counts=0
    for x in range(2,500):
        for shift in range(1,min(x,10)):
            X,Y=x,x-shift
            st=1,1,-shift
            for t in range(32):
                st,q=go(st,X%2)
                assert q==Y%2
                X,Y=step(X),step(Y)
                a,b,c=st
                assert b*Y==a*X+c
                counts+=1
    print('pair transitions checked:',counts)
    root=(1,1,-6)
    strict=[]
    for w in map(''.join,product('01',repeat=11)):
        if w.count('1')!=7:continue
        if any(3**w[:j].count('1')<=2**j for j in range(1,12)):continue
        st,out=read(root,w)
        if st==root:
            assert intercept(out)-intercept(w)==6*(3**7-2**11)
            assert out.count('1')==7
            strict.append(w)
            print('strict return',w,out,intercept(w),intercept(out))
    assert set(('11110101100','11110101010')).issubset(strict)
    # Every short string has a compatible positive starting class.
    total=0
    for c in product(('11110101100','11110101010'),repeat=9):
        w=''.join(c)
        x=(-intercept(w)*pow(3**w.count('1'),-1,2**len(w)))%2**len(w)+2**len(w)
        for j in c:
            y,pattern=shortcut(x,11);z,other=shortcut(x-6,11)
            assert pattern==j and other==read(root,j)[1] and z==y-6
            x=y
        total+=1
    print('concatenations of 9 blocks checked:',total)

if __name__=='__main__':check()
