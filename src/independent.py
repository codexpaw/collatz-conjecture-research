"""Cross-check finite widths against another count and a separate CF computation."""
from decimal import Decimal, localcontext
from bounds import B,least_n,convergents,best
from slices import analyze,peak_certificate
from peak import suffixes


def crosscheck():
    # The following decimals only check small convergents independently.
    with localcontext() as ctx:
        ctx.prec=400
        x=Decimal(3).ln()/Decimal(2).ln()
        a,b=1,0
        pairs=[]
        while b<=3**100:
            t=int(x)
            a,b=b,a+t*b
            if a: pairs.append((a,b))
            x=1/(x-t)
    assert pairs==list(convergents(3**100))
    for w in range(46,200):
        # Count lists by their largest symbol, using Pascal's recurrence.
        mn=max(2**71,3**(w-2))
        n=min(max(q, (2*mn)//(q+Q)+1) for q,Q in pairs if Q*(Q+q)>2*mn)
        assert n==least_n(w,pairs)
        K=w//2+2
        a=[0]*(K+1)
        for s in range(K+1):
            k=w-s-1
            C=(585*k+999)//1000
            ways=[1]+[0]*K
            for symbol in range(C):
                for j in range(1,K+1):
                    ways[j]+=ways[j-1]
            for j in range(K+1-s):
                a[j+s]+=(s+1)*((3**s+1)//2)*(k+1)*ways[j]
        assert all(t==B(w,i) for i,t in enumerate(a))
        # Minimize total highs over n windows by greedily filling capacities.
        rest=n; high=0
        for i,t in enumerate(a):
            take=min(t,rest)
            high+=take*i
            rest-=take
        assert rest==0 and 5*high>w*n, (w, rest, high, n)
        assert best(w,n)==(high,w*n)
    print('154 finite widths: independent Pascal count and greedy LP passed')
    for k in range(1,6):
        cnt,rank,T=peak_certificate(k)
        assert T<2**71
        words=list(suffixes(k))
        assert len(words)==cnt and min(len(analyze(w)) for w in words)==rank
        for w in words:
            assert max(analyze(w).values())+2<=T//(2**k)
    print('peak words through five edges: forward and backward generation agree')

if __name__=='__main__':
    crosscheck()
