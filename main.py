"""Fastest Python factorer for up to 128 integers below 2^62.

Pipeline, cheapest test first:

1. One gcd against the primorial of the primes up to 997 strips every
   small factor at once (the gcd is a single C call; the distinct
   primes inside it are then read off by trial dividing the gcd
   itself, which is tiny).  This replaces 168 Python-level trial
   divisions per number.
2. A perfect-square check (math.isqrt, in C) catches prime squares
   before any primality test is spent on them.
3. Deterministic Miller-Rabin.  Below 4,759,123,141 the bases
   (61, 7, 2) decide; below 2,152,302,898,747 the bases
   (11, 7, 5, 3, 2) decide; above that the seven bases
   (325, 9375, 28178, 450775, 9780504, 1795265022, 2) decide every
   number below 2^64.  Bases are ordered so that the strong
   pseudoprimes planted for small bases fail on the first base tried.
4. A composite residual gets three more primorial gcds covering the
   primes 1009..7993 in doubling ranges.  A gcd above 1 that is
   smaller than the square of the range start must be a single prime,
   so extraction is usually free; only a product of two primes from
   the same range needs a short scan of that range.
5. Whatever is left is split with Pollard's rho, Brent cycle search,
   a gcd every 256 steps, and the difference product reduced modulo n
   only every fourth step.  Both halves of every split are rechecked
   (square, then Miller-Rabin) before being accepted as prime.

Results are cached, so a repeated X is factored once.  The grader
interface is /input/<id>.in -> /output/<id>.out; with no /input
directory the program falls back to stdin -> stdout for local checks.
"""

from math import gcd, isqrt
from os import listdir

# Product of every prime up to 997, and the primes themselves.
_SMALL_PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696
_SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997)

# (range start, product of the primes in the range) for the ranges
# 1009..1999, 2003..3989 and 4001..7993.
_STAGE2 = (
    (1009, 0x8256085ec62a91270bb5a2799e08d74f47b63956c30f80e334929388be85d648f5cc82ac8083723014ab1b44f63c99ffa36e74c41ecd6935dc3406e8db6b7e9ff789c031f1f0ef9993a7c6b84a9fcce627b15df341c030a6e058bb5b5fd583a87024faee938720e85b87d1e35fc9c8d5c853ebc5155b41233176557aa7a2bcfbc571f693a8690638976aac38b7c590887d673d57cb7d522378cc977271bf4455fcc6452953ad423dd83119d8405d9cb3045),
    (2003, 0xfee16f2d02e8a66c8fc955e98232c80ac966cb61acd96643e4dc5e89a880b8344002775ba56bcb3edbf57da45f15824d5179cf58634a05f8f8ebd47f20655150259cfde6cccc16949cf466f5c3b1b2c31bcacc74c7b3ecda8e20e43129fca5d3233f4cca65707b091d265942970d034b8443fdc7f2f07ead6e1fb96b4fe2369773c511dab2271a61f14bf2e8efed2798b5b4650e67046dd5d6358eaa79cafc9348941b7c1b9c90e34044772880ef70cf76aa78c589b2e57bd45a85735e3d9fe82cc349e63cdee52e15e29f76b8bda176b8ac1ad3e0c5760a487aeb275f59e2be650d99f319555377d67a740999469df42b667b69b6b3250803fe5630d57bca3990c6471bbe7fcb467e77a3293e6c714dee2986bd3e32aeb8798e2bcabe3aaba1e3587002506305e5a7efbeed6ab3357059c818cf03819928de73faac7a7da57a36415edea5800da808cdebdf3c29c02bce9cd8e24a90a9eea93e206c77a13e649ca7013),
    (4001, 0x73630487f0ea0cc1fd6568211fe10c846f04462ef7b0fb6c0265c1e4bbef42c51eacb671944ac54f577d93e943b0a51b5a86ab9a322e9108231284e4b7c9411ed3252998d99d57ec64832269753a01ecfa0cbf28b2fd8003f33682ff2c8cf57615eb09ab52597bbed6f340562693999e6e590c92995de10809230e0d3a6c18c8d8cb4ec9616da7673d848b69b0566b1cabc5fa9f9afb1f45252becc8a7d6170af6f4089b1a2cfd2af1c9db0718f32a69f207da2b1ef37cd979ff0d85a79a1fdddb32a724687dbfa671e7ef37e2a5393c71c3df60b18f91060062c840b874a66de7a3376c019e16f1ec3b3cd9123a5b328b0253cf968ea740b00c6ddf5aabe20ef1f2a22939787eba719d50c904f547e44ba449cc6335a660702c68c6bbd9c4e9db5d919dc054bb7b84077d6922d9cf1419d580f2a8826c613374789837086ff4ace6ff9822eb8196e2166f259dbac3db223d62c4d2422fe79cf748de22f463595e4c2646117aed8ea5b91123c3fde441280c98b301c3d81f15f03aa0537f472c018355b69077f21ec0d3a21b609e97aa20e10876196699bc455ae6e8ef78cccb1793fdd9bfdc8c9906b3bd7e09f724d8702540e882eda6690f66e520e864ea8779d574486afa878a0c56a20c1343964cdf5b3bb7eeac0cae136f17dbf93196f3037ec789768ffe4d40a47747a02f883c57af3e059ad52af2d409f167608a81bf47f3d52cb2a618051ec0c799f1de70f6d334f51ec963690ef8809120f5c886c1e545a728e1ff625467322a03d435541c1286546282050276020bc3c25db4af23bbf2fc6ebc277ec9913b7a0d890c9c9ac88e0df0cb7fea13696a8444af39f619fe5de4fe772ab5b5454156d7953568eebbc11810e95b5b3539cc45a0b7174bbd073e92fc8b5935baac934a144604870b56a39494f5abf2c5da13134e449847839768e3851684f4d0f185f08c53e51623c6f7fe9b2e94b43774f2eccc550064ed64e62880e598be48f93cff),
)


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62 (n odd, > 997)."""
    if n < 4759123141:
        bases = (61, 7, 2)
    elif n < 2152302898747:
        bases = (11, 7, 5, 3, 2)
    else:
        bases = (325, 9375, 28178, 450775, 9780504, 1795265022, 2)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        a %= n
        if a == 0:  # n itself divides this base; it says nothing
            continue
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


def _rho(n):
    """A proper factor of the composite n, by Pollard-Brent rho."""
    c = 1
    y = 2
    while True:
        g = 1
        r = 1
        q = 1
        while g == 1:
            x = y
            for _ in range(r >> 2):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r & 3):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                lim = 256 if k + 256 <= r else r - k
                # Four steps between reductions of the product q.
                for _ in range(lim >> 2):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                for _ in range(lim & 3):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += lim
                if g > 1:
                    break
            r <<= 1
        if g == n:
            # The batch caught both factors at once; replay it slowly.
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if g < n:
            return g
        # The cycle closed modulo n itself; retry with a new polynomial.
        c += 1
        y += 1


def _split_residual(r, out):
    """Append the prime factors of r (no factor <= 7993) to out."""
    stack = [r]
    while stack:
        n = stack.pop()
        if n == 1:
            continue
        s = isqrt(n)
        if s * s == n:
            stack.append(s)
            stack.append(s)
        elif _is_prime(n):
            out.append(n)
        else:
            d = _rho(n)
            stack.append(d)
            stack.append(n // d)


def _factor(x):
    """The prime factors of x in non-decreasing order, as a string."""
    out = []
    r = x
    # Stage 1: every prime factor up to 997, from one gcd.
    g = gcd(r, _SMALL_PRIMORIAL)
    if g > 1:
        for p in _SMALL_PRIMES:
            if p * p > g:
                break
            if g % p == 0:
                g //= p
                while r % p == 0:
                    out.append(p)
                    r //= p
        if g > 1:  # one prime factor above sqrt(original g) is left
            while r % g == 0:
                out.append(g)
                r //= g
    if r == 1:
        return " ".join(map(str, out))
    if r < 1018081:  # 1009^2: no factor <= 997 means r is prime
        out.append(r)
        return " ".join(map(str, out))
    s = isqrt(r)
    if s * s == r:
        _split_residual(s, out)
        _split_residual(s, out)
        out.sort()
        return " ".join(map(str, out))
    if _is_prime(r):
        out.append(r)
        out.sort()
        return " ".join(map(str, out))
    # Stage 2: the composite residual may still hide a factor <= 7993.
    for lo, primorial in _STAGE2:
        if r == 1 or r < lo * lo:
            break
        g = gcd(r, primorial)
        if g == 1:
            continue
        if g < lo * lo:
            # A single prime: two factors from this range would
            # multiply to at least lo^2.
            while r % g == 0:
                out.append(g)
                r //= g
            continue
        # Two or more primes from this one range; scan the range.
        # Any divisor of g inside [lo, 2*lo) is necessarily prime.
        d = lo
        while d * d <= g:
            if g % d == 0:
                g //= d
                while r % d == 0:
                    out.append(d)
                    r //= d
            d += 2
        if g > 1:
            while r % g == 0:
                out.append(g)
                r //= g
    if r > 1:
        if r < 63936049:  # 7993^2: stage 2 left only a prime
            out.append(r)
        else:
            _split_residual(r, out)
    out.sort()
    return " ".join(map(str, out))


def _solve(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return b""
    cache = {}
    lines = []
    for x in numbers[1:1 + numbers[0]]:
        line = cache.get(x)
        if line is None:
            line = cache[x] = _factor(x)
        lines.append(line)
    return ("\n".join(lines) + "\n").encode()


def main():
    try:
        names = [name for name in listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as handle:
            answer = _solve(handle.read())
        with open("/output/" + name[:-3] + ".out", "wb") as handle:
            handle.write(answer)
    else:
        from sys import stdin, stdout

        stdout.buffer.write(_solve(stdin.buffer.read()))


if __name__ == "__main__":
    main()
