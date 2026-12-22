"""Local multiplicative-rank certificates for an odd record H >= 2^71."""
from itertools import combinations
from slices import det, prime_free, coefficients

H=2**71

def suffixes(k):
    # U=(P*x+R)/Q for the current suffix. H=U, x<=H.
    def rec(rem, w, p, r, q):
        if rem==0:
            yield w
            return
        v=1
        while True:
            P,R,Q=3*p,p+(r<<v),q<<v
            # QH <= PH+R. As qH>r, failure persists.
            if (Q-P)*H>R: break
            yield from rec(rem-1,(v,)+w,P,R,Q)
            v+=1
    yield from rec(k,(),1,0,1)

def certify(w, labels=(0,1,2)):
    k=len(w)
    reps=[(i,s) for i in range(k+1) for s in labels if i==0 or w[i-1]!=s]
    blocks={(i,j):coefficients(w[i:j]) for i in range(k+1) for j in range(i,k+1)}
    g={a:1 for a in reps}
    p2={a:1 for a in reps}
    p3=p2.copy()
    for A,B in combinations(reps,2):
        i,s=A
        j,t=B
        D=abs(det(s,t,blocks[i,j]))
        assert D>0
        rest=prime_free(D)
        for a in (A,B):
            g[a]*=rest
            p2[a]=max(p2[a],D&-D)
            p3[a]=max(p3[a],D//(D&-D)//rest)
    # (x_i+1) >= (2/3)^(k-i)*(H+1), and |F_s(x_i)|>=x_i-1.
    bad=[]
    for a in reps:
        d=k-a[0]
        if (g[a]*p2[a]*p3[a]+2)*3**d >= (H+1)*2**d: bad.append(a)
    return max(0,len(reps)-2-len(bad)),len(bad)

if __name__=='__main__':
    print("edges words rank_after_removing_2_and_3 max_uncertified_rows")
    for k in range(1,9):
        words=list(suffixes(k))
        ranks=[certify(w) for w in words]
        print(k,len(words),min(r[0] for r in ranks),max(r[1] for r in ranks))
