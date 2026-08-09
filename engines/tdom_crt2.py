#!/usr/bin/env python3
"""CRT driver v2 for the A133793 two-coverings engine: overdetermined CRT.

Difference from tdom_crt.py (frozen as the a(31) record): instead of a full
second run per term, each reconstruction uses CHECK_PRIMES extra primes beyond
the minimum. The integer is reconstructed from the minimal prime set, then
required to match the residues of every spare prime. Any process-local
corruption (race, overflow, bad merge) in any single modular run is
statistically certain to break that consistency, since independent runs cannot
conspire. Verification policy: record-backed sequences = gates +
overdetermined CRT; sequences with no prior record = full independent
second engine.
"""
import math
import subprocess

MOD_BIN = "./tdom_shard2"
CHECK_PRIMES = 2          # spare primes used only for consistency checking

def is_prime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d = n - 1; r = 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a, d, n)
        if x == 1 or x == n-1: continue
        for _ in range(r-1):
            x = x*x % n
            if x == n-1: break
        else:
            return False
    return True

def primes_below(start, k):
    out = []; x = start | 1
    while len(out) < k:
        if is_prime(x): out.append(x)
        x -= 2
    return out

PRIME_BANK = primes_below((1 << 62) - 1, 64)

def crt(residues, moduli):
    x = 0; M = 1
    for r, m in zip(residues, moduli):
        g = M % m
        inv = pow(g, -1, m)
        t = ((r - x) * inv) % m
        x += M * t
        M *= m
    return x % M

def shardcap_for(n, nt):
    lgnt = max(0, (nt-1).bit_length())
    return max(14, int(0.7*n) + 3 - lgnt)

def run_mod(n, prime, nt=16, capbits=None):
    cb = capbits if capbits is not None else shardcap_for(n, nt)
    out = subprocess.run([MOD_BIN, str(n), str(prime), str(cb), str(nt)],
                         capture_output=True, text=True, timeout=200000)
    if out.returncode != 0:
        raise RuntimeError(f"engine failed n={n} p={prime}: {out.stderr.strip()}")
    fm, gm = out.stdout.split()
    return int(fm), int(gm)

def num_primes_for(n, safety=2):
    cells = (n*n + 1)//2
    return math.ceil((cells + 1)/61) + safety

def reconstruct_checked(n, nt=16, verbose=True):
    """Overdetermined reconstruction: k needed primes + CHECK_PRIMES spares.
    Returns (f, g). Raises on any spare-prime inconsistency."""
    k = num_primes_for(n)
    primes = PRIME_BANK[:k + CHECK_PRIMES]
    fres, gres = [], []
    for p in primes:
        fm, gm = run_mod(n, p, nt)
        fres.append(fm); gres.append(gm)
    f = crt(fres[:k], primes[:k])
    g = crt(gres[:k], primes[:k])
    for i in range(k, k + CHECK_PRIMES):
        p = primes[i]
        if f % p != fres[i]:
            raise RuntimeError(f"CONSISTENCY FAIL n={n}: f mod {p} mismatch")
        if g % p != gres[i]:
            raise RuntimeError(f"CONSISTENCY FAIL n={n}: g mod {p} mismatch")
    if verbose:
        print(f"  n={n}: {k}+{CHECK_PRIMES} primes, spares consistent, "
              f"a has {len(str(f*g))} digits", flush=True)
    return f, g
