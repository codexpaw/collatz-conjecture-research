"""Exact finite checks for §9 of 03-orbit-minimum-clock-phase.md."""

from fractions import Fraction


def step(x):
    return (3 * x + 1) // 2 if x & 1 else x // 2


def first_hit(x, a):
    start = x
    k = 0
    for h in range(8192):
        if x == a:
            gain = Fraction(3**k, 2**h)
            return h, k, gain, a - gain * start
        k += x & 1
        x = step(x)
    raise AssertionError("fixture did not reach its stated root")


def first_crossing(x):
    """Use 64th powers to compare the running gain to x^(-1/64)."""
    y, p, q = x, 1, 1
    for t in range(1, x.bit_length()):
        before = y
        if y & 1:
            p *= 3
        y = step(y)
        q *= 2
        if p**64 * x < q**64:
            assert not (before & 1)
            assert (2 * p)**64 * x >= q**64
            return t, y, Fraction(p, q)
    return None


def floor_root(n, degree):
    lo, hi = 1, 1 << ((n.bit_length() + degree - 1) // degree)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**degree <= n:
            lo = mid
        else:
            hi = mid
    assert lo**degree <= n < (lo + 1)**degree
    return lo


def verify(x, a):
    t, y, g = first_crossing(x)
    h_x, _, a_x, r_x = first_hit(x, a)
    h_y, _, a_y, r_y = first_hit(y, a)
    assert h_x == t + h_y and y > a
    v = x
    for _ in range(t):
        assert v > a
        v = step(v)
    assert v == y
    e = y - g * x
    assert 0 <= 3 * e <= t
    assert a_y * g == a_x
    assert r_y == r_x - a_y * e
    # Beta=1/32. Test containment using conservative exact power brackets:
    # floor(y^beta) >= g * ceil(x^beta) + e.
    xlo = floor_root(x, 32)
    xhi = xlo if xlo**32 == x else xlo + 1
    ylo = floor_root(y, 32)
    assert r_y <= r_x
    assert r_y + a_y * ylo >= r_x + a_x * xhi
    assert y**128 <= x**127  # y <= x^(1-delta/2)
    return bool(e)


def inverse_unit(y, first_gap):
    for g in range(first_gap, first_gap + 6):
        numer = (y << g) - 1
        if numer % 3 == 0 and numer % 9 != 0:
            x = numer // 3
            assert x > 0 and x & 1
            return x
    raise AssertionError("missing legal unit inverse")


def parity_word(x, m):
    ans = 0
    for i in range(m):
        ans |= (x & 1) << i
        x = step(x)
    return ans


def main():
    checked = with_offset = 0
    for a in (1, 5, 7, 17):
        for big_gap in (192, 384, 768):
            sources = [a << big_gap]
            y = inverse_unit(a, big_gap)
            for depth in range(5):
                sources.append(y)
                if depth in (1, 3):
                    sources.append(y << 7)
                y = inverse_unit(y, 1 + depth % 3)
            for x in sources:
                with_offset += verify(x, a)
                checked += 1
    for m in range(1, 9):
        assert len({parity_word(x, m) for x in range(1 << m, 2 << m)}) == 1 << m
    for m in (64, 128, 256):
        assert first_crossing((1 << m) - 1) is None
    print(f"{checked} exact first-hit interval containments; {with_offset} with positive correction")
    print("8 binary-cylinder levels and 3 all-odd noncrossing controls passed")


if __name__ == "__main__":
    main()
