from bisect import bisect_right
from fractions import Fraction
from math import comb, factorial


def dyadic_base(n=400):
    """Exact finite part of the nonrepeating positive negative-addend bound."""
    N = [1, 1]
    power3 = [3**i for i in range(n + 1)]
    for t in range(2, n + 1):
        tail = [0] * (t + 2)
        for h in range(t, 0, -1):
            tail[h] = tail[h + 1] + comb(t - 1, h - 1)
        m = 1 << (t - 1)
        for b in range(1, min(29, t - 1) + 1):
            j = bisect_right(power3, 1 << (t - b))
            m = min(m, 2 * t + sum(N[:t - b + 1]) + tail[j])
        N.append(m)
    assert all(m**25 <= 1 << (24 * t) for t, m in enumerate(N))
    return N


def exact_constants():
    assert 2**10000 > 3**6309
    assert Fraction(398 * 6309, 10000) - 1 > Fraction(5, 8) * 400
    assert 5**125 * 3**75 > 2**409
    assert (Fraction(19, 10))**25 < 2**24
    assert (Fraction(19, 10))**2 * Fraction(9, 10) > 3
    assert (4 * 802)**25 < 2**(24 * 401)
    N = dyadic_base()
    q = Fraction(973, 1000)
    assert 2*q**25 > 1
    E = (sum(Fraction(v, 1 << t) for t, v in enumerate(N) if t >= 2)
         + q**401 / (1-q)) / 3
    terms = sum(E**j / factorial(j) for j in range(41))
    bound = 2 * (terms + E**41 / factorial(41) / (1-E/42))
    assert E < 42 and bound < 297
    print("negative-addend counting: 401 bases; 6 exact inequalities; single-excursion d<=296")
    print(f"certified upper for twice normalized loss factor: {float(bound):.8f}")


def compare(x, y, n):
    """Replay an explicitly given actual positive pair on the shortcut clock."""
    D = k = J = 0
    maxD = 0
    for t in range(n):
        assert x != y and 3**k >= 2**t
        a,b = x & 1, y & 1
        v=x-3**D*y
        assert v>0
        if a!=b:
            J+=1
        D1=D+a-b
        assert D1>=0
        x,y=(3**a*x+a)//2,(3**b*y+b)//2
        k+=a
        v1=x-3**D1*y
        assert 2*v1==3**a*v+a-b*3**D1
        if D1 == D and D:
            R=3**D-1
            s=(R & -R).bit_length()-1
            if v % (1<<s) == v1 % (1<<s) == 0:
                A=R>>s
                z,z1=v>>s,v1>>s
                assert (z&1)==a and 2*z1==3**a*z-a*A
            elif v % (1<<s):
                assert v % 2 == 0 and (v1 & -v1)*2==(v & -v)
        D=D1
        maxD=max(maxD,D)
    assert x==y and D==0 and 3**k>=2**n
    return J,maxD,x


def signed_replay(x, y, n):
    """Verify bilateral layers and real coalescence using exact fractions."""
    kx=ky=0
    history=[]
    cuts=[]
    flips=set()
    reflected=set()
    for t in range(n+1):
        D=kx-ky
        gx,gy=Fraction(3**kx,2**t), Fraction(3**ky,2**t)
        G=max(gx,gy)
        W=x-3**D*y if D>=0 else 3**(-D)*x-y
        psi=Fraction(x)/gx-Fraction(y)/gy
        assert Fraction(W)/G==psi
        history.append((D,G,W,psi))
        if t==n:
            assert x==y and D==0 and psi==0
            break
        assert x!=y
        a,b=x%2,y%2
        nx,ny=(3**a*x+a)//2,(3**b*y+b)//2
        dd=D+a-b
        ggx,ggy=gx*Fraction(3**a,2),gy*Fraction(3**b,2)
        GG=max(ggx,ggy)
        WW=nx-3**dd*ny if dd>=0 else 3**(-dd)*nx-ny
        pp=Fraction(nx)/ggx-Fraction(ny)/ggy
        assert pp==Fraction(WW)/GG
        assert pp-psi==Fraction(a)/(3*gx)-Fraction(b)/(3*gy)
        if a!=b:
            cuts.append(abs(abs(pp)-abs(psi)))
        else:
            R=(3**abs(D)-1)*(1 if D>0 else -1)
            assert 2*WW==3**a*W-a*R and GG==G*Fraction(3**a,2)
            if W*R<=0:
                assert abs(pp)>=abs(psi)
            if W*R>0 and WW*R<=0:
                assert 3*abs(W)<=abs(R)
                flips.add((D,W,WW))
            if not R:
                assert pp==psi
            else:
                q=(abs(R)&-abs(R)).bit_length()-1
                f=1<<q
                if W%f:
                    assert (WW&-WW)*2==(W&-W)
                if W%f==WW%f==0 and W*R>0 and WW*R>0:
                    A=abs(R)//f
                    sz,sz1=abs(W)//f,abs(WW)//f
                    assert sz%2==a and 2*sz1==3**a*sz-a*A
                    reflected.add(D)
        x,y=nx,ny
        kx+=a
        ky+=b
    lo=min(D for D,_,_,_ in history)
    hi=max(D for D,_,_,_ in history)
    gamma=min(g for _,g,_,_ in history)
    assert all(c<=Fraction(3**max(-lo,hi))/(3*gamma) for c in cuts)
    return x,lo,hi,flips,reflected


def T(x):
    return (3*x+1)//2 if x&1 else x//2


def F(z,a):
    return (3*z-a)//2 if z&1 else z//2


def word_cycle(z,a):
    x=z
    word=[]
    while not word or x!=z:
        assert 0<x and len(word)<64
        word.append(x&1)
        x=F(x,a)
    return word


def coefficients(word):
    P,C,Q=1,0,1
    for b in word:
        P,C,Q=3**b*P,3**b*C+b*Q,2*Q
    return P,C,Q


def fixed_layer(U,V,d):
    r=3**abs(d)-1
    q=(r&-r).bit_length()-1
    W=U-3**d*V if d>0 else 3**(-d)*U-V
    if W*d<=0 or W%(1<<q):
        return None
    return abs(W)>>q,r>>q,V if d>0 else U


def planted(base,d,m):
    r=3**abs(d)-1
    q=(r&-r).bit_length()-1
    A=r>>q
    z=base*A
    w=word_cycle(z,A)
    L=len(w)*m
    v=(1<<L)-base
    assert v>0
    x,y=(3**abs(d)*v+(z<<q),v)
    if d<0:
        x,y=y,x
    z0=z
    P,C,Q=coefficients(w)
    assert (P-Q)*z==A*C
    for b in w*m:
        assert x%2==y%2==z%2==b
        assert fixed_layer(x,y,d)==(z,A,min(x,y))
        x,y,z=T(x),T(y),F(z,A)
    assert z==z0
    assert Q**m*(A*min(x,y)+z)==P**m*(A*v+z)
    assert A*v+z==A*(1<<L)
    assert min(x,y)%2!=z%2
    return L


def repetitions(x,y,Tf):
    rows=[]
    kx=ky=0
    for _ in range(Tf+1):
        rows.append((x,y,kx-ky))
        kx+=x&1
        ky+=y&1
        x,y=T(x),T(y)
    assert all(x!=y for x,y,_ in rows[:-1])
    assert rows[-1][0]==rows[-1][1] and rows[-1][2]==0
    H=max(max(x,y) for x,y,_ in rows)
    B=max(abs(d) for _,_,d in rows)
    test_count=0
    i=0
    longest=0
    while i<Tf:
        ld=rows[i][2]
        if not ld:
            i+=1
            continue
        layer=[]
        j=i
        while j<=Tf and rows[j][2]==ld:
            dat=fixed_layer(*rows[j])
            if dat is None:
                break
            layer.append(dat)
            j+=1
        i=max(i+1,j)
        seen={}
        for jj,(z,A,v) in enumerate(layer):
            if z not in seen:
                seen[z]=jj
                continue
            ss=seen[z]
            L=jj-ss
            m=(len(layer)-1-ss)//L
            assert m>0
            z0,A0,v0=layer[ss]
            z1,A1,v1=layer[ss+m*L]
            assert (z0,A0)==(z1,A1)
            word=[u[0]%2 for u in layer[ss:jj]]
            P,C,Q=coefficients(word)
            assert (P-Q)*z==A*C
            assert Q**m*(A*v1+z)==P**m*(A*v0+z)
            assert (A*v0+z)%(Q**m)==0
            assert A*v0+z<=2*(3**B)*H
            assert m*L<=(A*v0+z).bit_length()-1
            test_count+=1
            longest=max(longest,m*L)
            break
    return test_count,longest


if __name__=="__main__":
    exact_constants()
    examples=[(48226573423,48226573419,36,66068648102),
              (5424185780903,5424185780897,44,7053584587706),
              (24952316880748539,24952316880748531,55,34650142958883647),
              (24952316880748539,24952316880748530,55,34650142958883647)]
    for x,y,n,w in examples:
        assert compare(x,y,n)==(4,1,w)
    print("four historical two-excursion positive pairs checked")

    u=signed_replay(6,5,5)
    pos=signed_replay(315,312,11)
    neg=signed_replay(312,315,11)
    assert u[:3]==(2,-1,1)
    assert pos[:4]==(38,-1,2,{(2,2,-1)})
    assert neg[:4]==(38,-2,1,{(-2,-2,1)})
    pc=signed_replay(48226573423,48226573419,36)
    nc=signed_replay(48226573419,48226573423,36)
    assert any(d>0 for d in pc[4]) and any(d<0 for d in nc[4])
    print("bilateral drift: three real first-clock merges, both signs, and both same-layer zero crossings checked")

    work=[planted(z,d,m) for D in range(1,6) for d in (-D,D)
          for z in (1,5,17) for m in (1,4,10)]
    pairs=[(48226573423,48226573419,36),(5424185780903,5424185780897,44),
           (24952316880748539,24952316880748531,55),
           (24952316880748539,24952316880748530,55),(315,312,11)]
    paired=[repetitions(a,b,T) for x,y,T in pairs for a,b in ((x,y),(y,x))]
    assert sum(n for n,_ in paired)>0
    print(f"{len(work)} targeted signed-layer integer fixtures; longest sharp tenure {max(work)} steps.")
    print(f"{len(paired)} actual counted merges; {sum(n for n,_ in paired)} internal repeats checked; longest {max(L for _,L in paired)} steps.")
