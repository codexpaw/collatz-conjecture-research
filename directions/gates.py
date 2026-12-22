"""Linear affine continuation and its exact arithmetic acceptance matrix."""
from fractions import Fraction as F
from itertools import product


def advance(x):
    assert x>0 and x%2
    t=3*x+1
    v=(t&-t).bit_length()-1
    return t>>v,v


def prefix(x,h):
    p=q=1
    r=0
    while q<h:
        y,v=advance(x)
        p,r,q=p*3,3*r+q,q<<v
        x=y
    return p,r,q,x


def rank(M):
    basis={}
    for a in M:
        row=list(map(F,a))
        for j in range(len(row)):
            x=row[j]
            if not x:continue
            if j not in basis:
                basis[j]=[r/x for r in row]
                break
            row=[v-x*b for v,b in zip(row,basis[j])]
    return len(basis)


def addresses(X):
    assert len(X)==len(set(X))
    cuts=[prefix(x,max(X)) for x in X]
    # Candidate odd endpoint after applying column j's branch string to x_i.
    Z=[[F(p*x+r,q) for p,r,q,_ in cuts] for x in X]
    A=[[int(z.denominator==1 and z.numerator%2) for z in row] for row in Z]
    n=len(X)
    assert A==[[int(i==j) for j in range(n)] for i in range(n)]
    assert all(Z[i][i]==cuts[i][3] for i in range(n))
    assert rank(Z)<=2 and rank(A)==n
    return rank(Z),rank(A)


def moment_tensor():
    for degree in (1,2,3,4):
        blocks=list(product((1,2,3),repeat=3))
        def act(x,w):
            for a in w: x=(3*x+1)/(1<<a)
            return x
        A=[[act(act(F(27),a),b)**degree for b in blocks] for a in blocks]
        assert rank(A)==degree+1
    print("Polynomial cut ranks for degrees 1..4 reached 2,3,4,5")


def square(n):
    # Diagonally paired indices at the four vertices of a square.
    V=list(product(range(n),repeat=4))
    for cut in [(0,),(0,1),(0,2),(0,3)]:
        other=[i for i in range(4) if i not in cut]
        M=[[0]*n**len(other) for _ in range(n**len(cut))]
        def index(t,ids):
            s=0
            for i in ids:s=n*s+t[i]
            return s
        for t in V:
            M[index(t,cut)][index(t,other)]=int(t[0]==t[2] and t[1]==t[3])
        assert rank(M)==(1 if cut==(0,2) else n**len(cut))
    print('Square ranks N=',n,'single / adjacent / opposite:',n,n*n,1)


def low_anchors(x,N,views):
    vals=[x]
    vs=[]
    while len(vals)<N:
        y,a=advance(vals[-1]);vs.append(a);vals.append(y)
    out=[]
    t=0
    for _ in range(views):
        h=max(vals[t:t+N])
        length=max(1,(h-1).bit_length())
        while len(vs)<t+length+N-1:
            y,a=advance(vals[-1]);vs.append(a);vals.append(y)
        assert len(set(vals[t:t+N]))==N
        assert len(set(tuple(vs[t+j:t+j+length]) for j in range(N)))==N
        out.append((t,length,h))
        t+=length
    return out


if __name__=='__main__':
    for n in (4,8,16,32,64):
        X=list(range(1,2*n,2))
        print("N, affine rank, admissibility rank",n,*addresses(X))
    x=27
    X=[]
    while x!=1:
        X.append(x);x,_=advance(x)
    print("Convergent orbit from 27 (all odd states before 1)",len(X),*addresses(X))
    print("Disjoint blocks on orbit 27, 4 origins",low_anchors(27,4,3))
    moment_tensor()
    for n in (2,3,5):square(n)
