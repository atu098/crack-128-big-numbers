# Crack 128 Big Numbers: factor up to 128 integers below 2^62, fastest wins.
# The hidden mixes are mostly large primes, smooth numbers, small-prime times
# large-prime products, prime powers, and strong pseudoprimes that trap weak
# primality tests, with only a few hard semiprimes per test, so the expensive
# part is Pollard rho on those few and Miller-Rabin on the primes.
# Trial division by the primes below 1000 is done with primorial gcds:
# primes are grouped 16 to a group and 4 groups to a super-group, and one
# C-implemented gcd against a group product tells whether any prime in
# that group can divide the number, skipping whole groups at once.
# After that trial pass a leftover below 10^6 must be prime, a leftover
# square or cube is split by isqrt/cbrt (prime powers are a whole test),
# and any other leftover is tested with deterministic Miller-Rabin bases:
# 2,7,61 below 4759123141, 2,3,5,7,11 below 1152302898747, and Sinclair's
# seven bases 2,325,9375,28178,450775,9780504,1795265022 below 2^64, so
# the planted pseudoprimes and Carmichael numbers cannot slip through.
# Composites go to Pollard rho with Brent cycle search, batching 256
# steps between gcds and accumulating differences without abs(); a failed
# polynomial backtracks step by step, then retries with the next constant.
# Repeated inputs are cached, factors are sorted at the end, and I/O follows
# the /input/<id>.in -> /output/<id>.out contract (env dirs honoured locally).
from os import environ, listdir
from math import gcd, isqrt, cbrt, prod

_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:: _i] = b"\x00" * ((999 - _i * _i) // _i + 1)
_primes = [i for i in range(2, 1000) if _sieve[i]]
_groups = []
for _i in range(0, len(_primes), 16):
    _ps = tuple(_primes[_i:_i + 16])
    _groups.append((prod(_ps), _ps[0], _ps))
_supers = []
for _i in range(0, len(_groups), 4):
    _gs = tuple(_groups[_i:_i + 4])
    _supers.append((prod(g[0] for g in _gs), _gs[0][1], _gs))
SUPERS = tuple(_supers)
del _sieve, _primes, _groups, _supers, _i


def is_prime(n):
    d = n - 1
    s = ((d & -d).bit_length() - 1)
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 1152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    c = 1
    while True:
        y = 2
        g = 1
        r = 1
        q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r // 4):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r % 4):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 256 if r - k > 256 else r - k
                for _ in range(lim // 4):
                    y = (y * y + c) % n
                    d = x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    q = q * d % n
                for _ in range(lim % 4):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def collect(n, out):
    if n < 1000000:
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        tmp = []
        collect(r, tmp)
        out.extend(tmp)
        out.extend(tmp)
        return
    r = round(cbrt(n))
    if r * r * r == n:
        tmp = []
        collect(r, tmp)
        out.extend(tmp)
        out.extend(tmp)
        out.extend(tmp)
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    collect(d, out)
    collect(n // d, out)


def factorize(x):
    out = []
    n = x
    for sp, sfp, groups in SUPERS:
        if n == 1 or sfp * sfp > n:
            break
        if gcd(n, sp) == 1:
            continue
        for gp, gfp, ps in groups:
            if n == 1 or gfp * gfp > n:
                break
            if gcd(n, gp) == 1:
                continue
            for p in ps:
                if p * p > n:
                    break
                if n % p == 0:
                    while n % p == 0:
                        n //= p
                        out.append(p)
                    if n == 1:
                        break
    if n > 1:
        collect(n, out)
    out.sort()
    return " ".join(map(str, out))


def main():
    inp = environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = listdir(inp)[0]
    with open(inp + "/" + name, "rb") as f:
        data = f.read().split()
    nums = list(map(int, data[1:]))
    cache = {}
    lines = []
    for x in nums:
        line = cache.get(x)
        if line is None:
            line = factorize(x)
            cache[x] = line
        lines.append(line)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(outd + "/" + out_name, "w") as f:
        f.write("\n".join(lines) + "\n")


main()
