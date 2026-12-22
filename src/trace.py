"""Exact arithmetic for the reduced odd Collatz map and its residue observations."""
from itertools import product
from math import comb


def odd_step(x):
    assert x > 0 and x % 2
    v = ((3*x+1) & -(3*x+1)).bit_length()-1
    return (3*x+1) >> v, v


def encoded(x, r):
    """First digit gives v mod 2. Each ternary lift gives one more trit."""
    y, v = odd_step(x)
    a = 2 if y % 3 == 1 else 1
    d, modulus = 2, 3
    for _ in range(1, r):
        modulus *= 3
        for e in (a, a+d, a+2*d):
            if pow(2, e, modulus)*y % modulus == (3*x+1) % modulus:
                a = e
                break
        else:
            raise ArithmeticError
        d *= 3
    return a, (v-a)//d


def bit_seed(word):
    """The unique odd residue mod 2^(1+sum(word)) with this exact prefix."""
    power = coeff = 1
    additive = 0
    for v in word:
        additive = 3*additive + power
        coeff *= 3
        power <<= v
    return (power-additive)*pow(coeff, -1, 2*power) % (2*power)


def third_seed(word):
    """Residue mod 3^len(word) of the endpoint."""
    modulus = 3**len(word)
    end = 0
    for v in word:
        end = (3*end + 1)*pow(2, -v, modulus) % modulus
    return end


def run(x, k):
    vs = []
    for _ in range(k):
        x, v = odd_step(x)
        vs.append(v)
    return x, tuple(vs)


def shortcut(x, t):
    odds = 0
    code = 0
    for j in range(t):
        if x % 2:
            odds += 1
            code += 1 << j
            x = 3*x+1
        x //= 2
    return x, odds, code


def h_min(t, b):
    # Strict inequality 2^(t-b) < 2*3^h, for the non-exceptional starts.
    h, p = 0, 2 << b
    while p <= 1 << t:
        h, p = h+1, 3*p
    return max(1, h)


def capacity(t, b, d, language):
    """Upper bound on non-exceptional t-bit patterns, by visible word length.
    language(k) gives all allowed length-k strings in 1..d.
    The h-th odd step is taken, but its valuation may be incomplete.
    """
    total = 0
    for h in range(h_min(t, b), t+1):
        k = h-1
        for a in language(k):
            g = (t-1-sum(a))//d
            if g >= 0:
                total += comb(k+g, k)
    return total


def check():
    for x in range(1, 50000, 2):
        y, v = odd_step(x)
        assert y % 6 == (5 if v % 2 else 1)
        for r in range(1, 8):
            d = 2*3**(r-1)
            a, g = encoded(x, r)
            assert 1 <= a <= d and g >= 0 and v == a+d*g
        end, word = run(x, 9)
        assert x % (2 << sum(word)) == bit_seed(word)
        assert end % 3**9 == third_seed(word)
    print('odd map, mod 6 through mod 4374, and both endpoint residues: 25000 starts')
    for k in range(1, 10):
        for word in product((1,2,3), repeat=k):
            seed = bit_seed(word)
            assert run(seed, k)[1] == word
    print('prefix realization: 29523 words')
    # For fixed t,b the capacity is attained by abstract bit patterns before
    # imposing endpoint height. Check against all odd starters modulo 2^t.
    for t in range(2, 17):
        record = {}
        for x in range(1, 2**t, 2):
            end,h,bits = shortcut(x,t)
            assert bits not in record
            _,word = run(x,h-1)
            record[bits] = (h,word)
        for b in [0,2,4]:
            for d in [2,6]:
                for visible in [1,2]:
                    def singleton(k):
                        return [(visible,)*k]
                    got=sum(h >= h_min(t,b) and all((v-visible)%d==0 for v in w)
                            for h,w in record.values())
                    assert got == capacity(t,b,d,singleton), (t,b,d,visible,got)
    print('finite capacity equals exhaustive binary cylinder counts: 180 tests')
    # Every length-r word occurs arbitrarily far above the unit cycle.
    for t in range(6, 14):
        for x in range(1, 2**t, 2):
            y, w = run(x,4)
            for i in range(5):
                z, u = run(x+((2*i+2)<<sum(w)),4)
                assert w==u and z-y==(2*i+2)*3**4
    print('affine lifts: 40800 tests')


if __name__ == '__main__':
    check()
