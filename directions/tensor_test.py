"""No division in the selection of the signed identity minor."""
from math import gcd, prod
from fractions import Fraction as F
from contrasts import rows,finite_certificate
from denominators import refine


def witnesses(x,N):
    data=list(rows(x,N))
    fac=refine([z for *_,a,b in data for z in (a,b)])
    keep=[]
    for i,(_,v,t,a,b) in sorted(enumerate(data),key=lambda j:j[0],reverse=True):
        if v!=1: continue
        new_gcd=[gcd(a*b,data[j][3]*data[j][4]) for j,w in keep]
        if prod(new_gcd)>=a*b:continue
        if any(g*w>=data[j][3]*data[j][4] for g,(j,w) in zip(new_gcd,keep)):continue
        keep=[(j,g*w) for g,(j,w) in zip(new_gcd,keep)]+[(i,prod(new_gcd))]
    ids=[i for i,_ in keep]
    assert len(ids)==finite_certificate(x,N)
    # A coprime composite atom C is enough. Any prime p|C and threshold
    # k = u*nu_p(C) realizes exactly the same column as C^u here.
    W=[]
    for i in ids:
        for c,col in fac.items():
            k=max(col[2*i],col[2*i+1])
            if k and all(max(col[2*j],col[2*j+1])<k for j in ids if j!=i):
                a=[int(col[2*j]>=k)-int(col[2*j+1]>=k) for j in ids]
                assert abs(a[ids.index(i)])==1 and sum(map(abs,a))==1
                W.append((c,k,a[ids.index(i)]))
                break
        else: raise AssertionError(i)
    for i in ids:
        u,v=data[i][-2:]
        a=[(int(u%c**k==0)-int(v%c**k==0))*e for c,k,e in W]
        assert a==[int(i==j) for j in ids]
    print(x,N,len(ids),'signed unit minor, checked directly')
    return list(zip([i+1 for i in ids],W))


def main():
    # s=log2(1.03)+b/(b+q), b>=0, q>=max(1,64b)
    assert F(103,100)**1040 < 2**49 # 49/1040=1/16-1/65
    assert F(13,15)**2 * 2 > F(6,5)**2
    assert 3**16<4**15
    print('ATG error constants verified using integers')
    for x,n in [(1,100),(27,100),(837799,195),(4890328815,350),(2**96-1,95)]:
        w=witnesses(x,n)
        if x==27:
            print("27, first 6 witnesses (date, (coprime atom, threshold, sign))",w[:6])


if __name__=='__main__':main()
