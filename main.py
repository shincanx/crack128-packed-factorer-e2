import os
import sys
from math import gcd, isqrt, prod

STRIP_B = 30000
GROUP = 6
BATCH = 64


def sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            bs[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    out = []
    i = bs.find(1, 2)
    while i != -1:
        out.append(i)
        i = bs.find(1, i + 1)
    return out


def _jacobi(a, n):
    a %= n
    t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0


def is_prime(n):
    # Baillie-PSW: Miller-Rabin base 2 plus strong Lucas test.
    # No counterexample exists below 2^64. Caller checks squares first
    # and n is coprime to all small primes (batch strip ran before).
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    dd = 5
    while True:
        j = _jacobi(dd, n)
        if j == -1:
            break
        if j == 0:
            return abs(dd) == n
        dd = -(dd + 2) if dd > 0 else -(dd - 2)
    q = (1 - dd) // 4
    # Strong Lucas with P=1: n+1 = d2 * 2^s, d2 odd.
    d2 = n + 1
    s = 0
    while d2 % 2 == 0:
        d2 //= 2
        s += 1
    inv2 = (n + 1) // 2
    u, v, qk = 1, 1, q
    for bit in bin(d2)[3:]:
        u, v, qk = u * v % n, (v * v - 2 * qk) % n, qk * qk % n
        if bit == "1":
            u, v = (u + v) * inv2 % n, (dd * u + v) * inv2 % n
            qk = qk * q % n
    if u == 0 or v == 0:
        return True
    for _ in range(s - 1):
        v = (v * v - 2 * qk) % n
        qk = qk * qk % n
        if v == 0:
            return True
    return False


def lcm_exponent(primes, bound):
    parts = []
    for p in primes:
        if p > bound:
            break
        q = p
        while q * p <= bound:
            q *= p
        parts.append(q)
    return prod(parts)


def lucas_v(p_param, e, mod):
    # V_e for Lucas sequence with Q=1, V_0=2, V_1=p_param, modulo mod.
    # Binary ladder keeping (V_k, V_{k+1}).
    if e == 0:
        return 2 % mod
    vk = p_param % mod
    vk1 = (p_param * p_param - 2) % mod
    for bit in bin(e)[3:]:
        if bit == "0":
            # k -> 2k: V_2k = V_k^2-2 ; V_2k+1 = V_k*V_{k+1}-P
            vk, vk1 = (vk * vk - 2) % mod, (vk * vk1 - p_param) % mod
        else:
            # k -> 2k+1: V_2k+1 = V_k*V_{k+1}-P ; V_2k+2 = V_{k+1}^2-2
            vk, vk1 = (vk * vk1 - p_param) % mod, (vk1 * vk1 - 2) % mod
    return vk


def packed_brent(nums, r_cap=None):
    """Return dict mapping each n in nums to a proper factor."""
    found = {}
    for start in range(0, len(nums), GROUP):
        grp = nums[start : start + GROUP]
        rem = list(range(len(grp)))
        c = 1
        y = 2
        r = 1
        mod = prod(grp)
        while rem:
            x = y
            for _ in range(r):
                y = (y * y + c) % mod
            k = 0
            restart = False
            while k < r and rem:
                ys = y
                q = 1
                lim = BATCH if r - k > BATCH else r - k
                for _ in range(lim):
                    y = (y * y + c) % mod
                    q = q * (x - y) % mod
                if gcd(q, mod) > 1:
                    stuck = False
                    for i in list(rem):
                        n = grp[i]
                        d = gcd(q, n)
                        if 1 < d < n:
                            found[n] = d
                            rem.remove(i)
                        elif d == n:
                            yy = ys % n
                            got = 0
                            for _ in range(lim):
                                yy = (yy * yy + c) % n
                                dd = gcd(x - yy, n)
                                if 1 < dd < n:
                                    got = dd
                                    break
                            if got:
                                found[n] = got
                                rem.remove(i)
                            else:
                                stuck = True
                    if stuck and rem:
                        restart = True
                        break
                    if rem and len(rem) < len(grp):
                        # Repack onto the survivors: narrower modulus,
                        # same walk (anchor and position reduce mod it).
                        grp = [grp[i] for i in rem]
                        rem = list(range(len(grp)))
                        mod = prod(grp)
                        y %= mod
                        x %= mod
                k += BATCH
            if restart:
                c += 1
                y = 2
                r = 1
                mod = prod(grp[i] for i in rem)
                continue
            r *= 2
            if r_cap is not None and r > r_cap:
                break
            if rem and len(rem) * 2 <= len(grp):
                mod = prod(grp[i] for i in rem)
                y %= mod
                grp = [grp[i] for i in rem]
                rem = list(range(len(grp)))
    return found


def factor_all(values):
    primes = sieve(STRIP_B)
    # entries: [residual, factors]
    entries = [[v, []] for v in values]
    # Batch strip: chunk primorials, tested against the product of all inputs.
    chunks = [
        (prod(primes[i : i + 16]), primes[i : i + 16])
        for i in range(0, len(primes), 16)
    ]
    big = prod(values)
    active = [entry for entry in entries if entry[0] > 1]
    for chunk_prod, chunk_primes in chunks:
        if not active:
            break
        if gcd(big % chunk_prod, chunk_prod) == 1:
            continue
        for entry in active:
            n = entry[0]
            if n == 1 or gcd(n, chunk_prod) == 1:
                continue
            for p in chunk_primes:
                if p * p > n:
                    break
                while n % p == 0:
                    entry[1].append(p)
                    n //= p
                if n == 1:
                    break
            entry[0] = n
        active = [entry for entry in active if entry[0] > 1]
    # Worklist of composite residuals: (entry_index, n)
    work = []
    for idx, entry in enumerate(entries):
        n = entry[0]
        if n > 1:
            work.append((idx, n))
    stage = 0
    while work:
        # Classify: primes and prime squares leave the worklist.
        nxt = []
        composites = []
        for idx, n in work:
            if n == 1:
                continue
            s = isqrt(n)
            if s * s == n:
                nxt.append((idx, s))
                nxt.append((idx, s))
            elif n <= STRIP_B * STRIP_B or is_prime(n):
                entries[idx][1].append(n)
            else:
                composites.append((idx, n))
        work = nxt
        if not composites:
            continue
        uniq = sorted({n for _, n in composites}, reverse=True)
        splits = {}
        if stage == 0:
            # Cheap packed Brent first: splits everything with a
            # smallish factor before pricier stages run.
            splits = packed_brent(uniq, r_cap=2048)
            stage = 1
        elif stage == 1 and len(uniq) <= 24:
            # Packed Pollard p-1 (C-speed pow over CRT-packed moduli).
            e_pm1 = lcm_exponent(primes, 2000)
            e_pm1_small = lcm_exponent(primes, 200)
            for start in range(0, len(uniq), 8):
                grp = uniq[start : start + 8]
                mod = prod(grp)
                val = pow(2, e_pm1, mod) - 1
                if gcd(val, mod) == 1:
                    continue
                for n in grp:
                    d = gcd(val, n)
                    if 1 < d < n:
                        splits[n] = d
                    elif d == n:
                        d2 = gcd(pow(2, e_pm1_small, n) - 1, n)
                        if 1 < d2 < n:
                            splits[n] = d2
                        else:
                            d3 = gcd(pow(3, e_pm1_small, n) - 1, n)
                            if 1 < d3 < n:
                                splits[n] = d3
            stage = 2
        elif stage == 2 and len(uniq) <= 24:
            # Packed Williams p+1 via Lucas V ladder.
            e_lucas = lcm_exponent(primes, 500)
            for start in range(0, len(uniq), 8):
                grp = uniq[start : start + 8]
                mod = prod(grp)
                val = lucas_v(3, e_lucas, mod) - 2
                if gcd(val, mod) == 1:
                    continue
                for n in grp:
                    d = gcd(val, n)
                    if 1 < d < n:
                        splits[n] = d
            stage = 3
        else:
            splits = packed_brent(uniq)
            stage = 3
        for idx, n in composites:
            d = splits.get(n)
            if d:
                work.append((idx, d))
                work.append((idx, n // d))
            else:
                work.append((idx, n))
    out = []
    for _, factors in entries:
        factors.sort()
        out.append(" ".join(map(str, factors)))
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    name = None
    data = None
    if os.path.isdir(in_dir):
        files = sorted(os.listdir(in_dir))
        if files:
            name = files[0]
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
    if data is None:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    values = nums[1 : 1 + nums[0]] if nums else []
    # Dedupe while keeping order.
    uniq = list(dict.fromkeys(values))
    solved = dict(zip(uniq, factor_all(uniq)))
    text = "\n".join(solved[v] for v in values) + "\n"
    if name is not None:
        base = os.path.basename(name)
        out_name = base[:-3] + ".out" if base.endswith(".in") else base + ".out"
        os.environ.setdefault("MAKEFUN_OUTPUT_DIR", "/output")
        os.makedirs(os.environ["MAKEFUN_OUTPUT_DIR"], exist_ok=True)
        with open(os.path.join(os.environ["MAKEFUN_OUTPUT_DIR"], out_name), "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
