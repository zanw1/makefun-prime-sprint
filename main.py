"""Prime Sprint: fastest prime counter.

Reads one integer N from /input/<id>.in and writes pi(N), the number of
primes <= N, to /output/<id>.out (MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR
override the directories for the local grade driver).

Method, by size of N:
  * N <= 32: table.
  * N <= 1,250,000: direct odd-only sieve seeded with a mod-30030 wheel
    template (slots coprime to 3, 5, 7, 11, 13), marking from p = 17.
  * Larger N: Lehmer prime counting with a = pi(N^(1/4)) + 7,
        pi(N) = phi(N, a) + (b + a - 2)(b - a + 1)/2 - P2 - P3,
    b = pi(N^(1/2)), P2 = sum_{i=a}^{b-1} pi(N / p_{i+1}) and
    P3 = sum_{i=a}^{c-1} sum_{j=i}^{b_i-1} (pi(N / (p_{i+1} p_{j+1})) - j),
    c = pi(N^(1/3)).  Three accelerations make this fast in pure Python:

    1. Hard leaves in phi(x, s).  The phi recursion stops as soon as
       x <= N / p_{a+1} and p_{s+1}^3 > x: then every integer <= x that is
       coprime to the first s primes is 1, a prime > p_s, or a product of
       two such primes, so
           phi(x, s) = 1 + pi(x) - s + sum_{i=s}^{pi(sqrt(x))-1}
                           (pi(x / p_{i+1}) - i),
       with pi of the small arguments read from a dense table.  This cuts
       the phi tree from ~225k nodes to ~5.5k at N = 10^9.  The pi(x)
       terms are deferred and batched (see 2); the recursion carries a
       +/-1 coefficient so each deferred term keeps its sign.  Leaves at
       s = 6 use the mod-210 wheel (primes 2, 3, 5, 7) plus inclusion of
       11 and 13.
    2. Batched pi queries over one sieve.  A single odd-only sieve up to
       Y = N / p_{a+1} (wheel-seeded as above) serves both the P2 terms
       pi(N / p_{i+1}) and the deferred leaf pi(x) terms.  Each batch of
       endpoints is sorted and swept once: the count of set flags between
       consecutive endpoints is read from the low half of zlib.adler32
       (for 0/1 flags that half is 1 + the count, exact while a segment
       holds < 65521 set flags; longer segments fall back to
       bytearray.count), so the whole batch costs one C-speed scan of
       the flags instead of a Python loop per query.
    3. P3's inner sum is a nested map (floor-divide, table lookup) so it
       runs in C; only the ~120 outer iterations are Python.

Everything is computed at run time from N; the only tables are the small
wheel / pi tables built by sieving inside the process.  After writing the
answer the process exits via os._exit to skip interpreter teardown, which
is a measurable slice of the per-case CPU budget.
"""

import os

_SMALL = (0, 0, 1, 2, 2, 3, 3, 4, 4, 4, 4, 5, 5, 6, 6, 6, 6, 7, 7, 8, 8,
          8, 8, 9, 9, 9, 9, 9, 9, 10, 10, 11, 11)


def _wheel_template():
    """Odd slots of one mod-30030 period, 1 where coprime to 3..13.

    Slot k stands for the number 2k+1 within the period; slot 0 (the
    number 1) stays set.  For w >= 13, pi(w) = (set slots up to w) + 5,
    the +5 covering the primes 2, 3, 5, 7, 11, 13 net of the slot for 1.
    """
    t = bytearray(b"\x01") * 15015
    for p in (3, 5, 7, 11, 13):
        s = (p - 1) // 2
        t[s::p] = bytes((15015 - 1 - s) // p + 1)
    return t


def _sieve_flags(limit, primes):
    """Odd-only prime flags up to limit (see _wheel_template for layout).

    `primes` must contain every prime up to sqrt(limit); marking starts
    at p = 17 because the wheel template already cleared 3..13.
    """
    slots = (limit + 1) // 2
    t = _wheel_template()
    flags = bytearray(t * ((slots + 15014) // 15015))
    del flags[slots:]
    for p in primes:
        if p < 17:
            continue
        if p * p > limit:
            break
        s = p * p // 2
        flags[s::p] = bytes((slots - 1 - s) // p + 1)
    return flags


def _direct(n):
    """pi(n) by direct sieve, for n <= 1,250,000 (and n > 32)."""
    # Primes up to sqrt(n) by trial marking on the fly: p is prime iff
    # its slot survived the smaller markings.
    slots = (n + 1) // 2
    t = _wheel_template()
    flags = bytearray(t * ((slots + 15014) // 15015))
    del flags[slots:]
    p = 17
    while p * p <= n:
        if flags[p // 2]:
            s = p * p // 2
            flags[s::p] = bytes((slots - 1 - s) // p + 1)
        p += 2
    return flags.count(b"\x01") + 5


def _lehmer(n):
    from itertools import accumulate, compress
    from math import isqrt
    from operator import mul
    from zlib import adler32

    # Small primes and a dense pi table up to 40,000: covers pi(sqrt(n)),
    # every P3 argument, and every hard-leaf S2 argument (bounded by
    # roughly Y^(2/3) < 27,000 at n = 10^9).
    lim = 40000
    slots = (lim + 1) // 2
    f = bytearray(b"\x01") * slots
    f[0] = 0
    for p in range(3, isqrt(lim) + 1, 2):
        if f[p // 2]:
            s = p * p // 2
            f[s::p] = bytes((slots - 1 - s) // p + 1)
    primes = [2] + list(compress(range(3, lim + 1, 2), f[1:]))
    full = bytearray(lim + 1)
    full[2] = 1
    full[3::2] = f[1:]
    pi_x = list(accumulate(full))

    # Mod-210 wheel table for phi(x, 4) (primes 2, 3, 5, 7).
    wf = bytearray(b"\x01") * 210
    wf[0] = 0
    for p in (2, 3, 5, 7):
        wf[p::p] = bytes((209 - p) // p + 1)
    w4 = list(accumulate(wf))

    a = pi_x[isqrt(isqrt(n))] + 7
    b = pi_x[isqrt(n)]
    c = pi_x[round(n ** (1 / 3))]
    while primes[c] ** 3 <= n:
        c += 1
    while c > 0 and primes[c - 1] ** 3 > n:
        c -= 1

    y = n // primes[a]
    flags = _sieve_flags(y, primes)
    # Hard-leaf threshold per s: leaf when x <= thresh[s], i.e. x is in
    # sieve range and p_{s+1}^3 > x (no triple products).
    thresh = [min(y, primes[s] ** 3 - 1) for s in range(a + 1)]

    # phi(n, a) by explicit stack; hard leaves defer their pi(x) term.
    phi_sum = 0
    leaves = []
    stack = [(n, a, 1)]
    get = pi_x.__getitem__
    while stack:
        x, s, coeff = stack.pop()
        if s == 6:
            v = x // 11
            w = x // 13
            u = x // 143
            phi_sum += coeff * ((x // 210) * 48 + w4[x % 210]
                                - (v // 210) * 48 - w4[v % 210]
                                - (w // 210) * 48 - w4[w % 210]
                                + (u // 210) * 48 + w4[u % 210])
        elif x <= thresh[s]:
            t = pi_x[isqrt(x)]
            s2 = 0
            for i in range(s, t):
                s2 += pi_x[x // primes[i]] - i
            phi_sum += coeff * (1 - s + s2)
            leaves.append((x, coeff))
        else:
            stack.append((x, s - 1, coeff))
            stack.append((x // primes[s - 1], s - 1, -coeff))

    mv = memoryview(flags)

    def sweep(idx_sorted):
        """Cumulative set-flag counts at sorted slot indices."""
        starts = [0] + idx_sorted[:-1]
        seg = [(adler32(mv[s:e]) & 65535) - 1 if e - s <= 300000
               else flags.count(b"\x01", s, e)
               for s, e in zip(starts, idx_sorted)]
        return list(accumulate(seg))

    # Deferred leaf pi(x) terms: pi(x) = cumulative count + 5.
    leaves.sort()
    cum = sweep([(x + 1) // 2 for x, _ in leaves])
    phi_sum += sum(map(mul, [cf for _, cf in leaves],
                       [v + 5 for v in cum]))

    total = phi_sum + (b + a - 2) * (b - a + 1) // 2

    # P2: endpoints n // p_i decrease with i, so reversed is ascending.
    p2_idx = [(n // p + 1) // 2 for p in primes[a:b]]
    p2_idx.reverse()
    total -= sum(sweep(p2_idx)) + 5 * len(p2_idx)

    # P3, inner sum via nested map.
    if a < c:
        p3 = 0
        for i in range(a, c):
            w = n // primes[i]
            bw = pi_x[isqrt(w)]
            if bw > i:
                p3 += (sum(map(get, map(w.__floordiv__, primes[i:bw])))
                       - (i + bw - 1) * (bw - i) // 2)
        total -= p3
    return total


def pi_count(n):
    if n <= 32:
        return _SMALL[n] if n >= 0 else 0
    if n <= 1_250_000:
        return _direct(n)
    return _lehmer(n)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    # Exactly one *.in file is present; sort for determinism anyway.
    name = sorted(nm for nm in os.listdir(in_dir)
                  if nm.endswith(".in"))[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        n = int(fh.read())
    ans = pi_count(n)
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    fd = os.open(out_path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    os.write(fd, str(ans).encode() + b"\n")
    os.close(fd)
    # Skip interpreter teardown; the answer is already flushed to disk.
    os._exit(0)


if __name__ == "__main__":
    main()
