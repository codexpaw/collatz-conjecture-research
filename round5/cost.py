"""Exact finite clock cost by counts. No optimization over message alphabets."""
from collections import Counter, defaultdict
from fractions import Fraction
from math import fsum, log2, prod


def bit(x):
    return x.numerator & 1


def step(x):
    if isinstance(x, int):
        return (3*x+1)//2 if x&1 else x//2
    if x.denominator % 2 == 0:
        raise ValueError("an odd denominator is required")
    return (3*x+1)/2 if bit(x) else x/2


def orbit(x, n):
    out = []
    for _ in range(n):
        out.append(x)
        x = step(x)
    return out


def encode(x, d, parity):
    p = 1 << d
    if not parity:
        return x.numerator * pow(x.denominator, -1, p) % p
    ans = 0
    for i in range(d):
        ans |= bit(x) << i
        x = step(x)
    return ans


def table(x, n, d, parity):
    a = orbit(x, 2*n-1)
    code = {v: encode(v, d, parity) for v in set(a)}
    b = [code[v] for v in a]
    return Counter((b[i], b[j], b[i+j]) for i in range(n) for j in range(n))


def solve(hist, d):
    # Return sum k log_2(k) / mass as a formal coefficient list,
    # and the minimum number of deterministic rules.
    mass = sum(hist.values())
    if mass == 0 or d < 0:
        raise ValueError
    terms = Counter()
    nodes = {0: hist}
    for i in range(d):
        nxt = defaultdict(list)
        for node, rows in nodes.items():
            freq = [0, 0]
            for item in rows:
                x, y, z = item
                r = ((x ^ y ^ z) >> i) & 1
                u = ((x >> i) & 1) + 2*((y >> i) & 1)
                freq[r] += hist[item]
                nxt[8*node+4*r+u].append(item)
            if all(freq):
                terms[sum(freq)] += 1
                for f in freq:
                    terms[f] -= 1
        nodes = nxt
        # Each row after the first split is a triple, its weight is in hist.
        if all(len(g) == 1 for g in nodes.values()):
            break
    chi = {node: 1 for node in nodes}
    for _ in range(i+1 if d else 0):
        best = defaultdict(int)
        for node, k in chi.items():
            best[node//4] = max(best[node//4], k)
        chi = Counter()
        for key, k in best.items():
            chi[key//2] += k
    exact = tuple(sorted((k,v) for k,v in terms.items() if v and k > 1))
    return mass, exact, chi[0]


def bits(result):
    n, terms, _ = result
    return fsum(k*v*log2(k) for k,v in terms)/n


def rational_power(result):
    """2^(mass * cost), exact. Use only on small tables."""
    _, terms, _ = result
    return prod(Fraction(k)**(k*v) for k,v in terms)


if __name__ == "__main__":
    print("seed  N  d  C_bits   rules   H_direct")
    for x,n in [(1,16),(3,64),(3,512),(27,32),(27,64),(27,128),
                (703,64),(837799,128),(2**200-1,64),(-1,32),(-5,32),
                (-17,32),(Fraction(1,5),32),(Fraction(1,7),32)]:
        d = (max(orbit(x,2*n-1)).bit_length()
             if isinstance(x,int) and x>0 else 32)
        t = table(x,n,d,False)
        msg = Counter()
        for (a,b,z), f in t.items():
            msg[a^b^z] += f
        hd = fsum(v*log2(n*n/v) for v in msg.values())/(n*n)
        ans = solve(t,d)
        assert ans == solve(table(x,n,d,True), d)
        assert bits(ans) <= min(log2(ans[2]), hd)+1e-10
        print(str(x) if x<10**9 else '2^200-1', n,d,
              f"{bits(ans):.8f}",ans[2],f"{hd:.8f}")
