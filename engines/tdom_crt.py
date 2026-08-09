#!/usr/bin/env python3
"""CRT driver for the two-coverings total-domination engine (A133793).

Runs the modular covering DP (./tdom_mod) over a bank of ~62-bit primes,
collects f mod p and g mod p, and reconstructs the TRUE integers f and g by
the Chinese Remainder Theorem (pure-Python bignum, no external deps). Then
a(n) = f * g.

Correctness ladder (must all pass before any production run):
  1. each prime run reproduces exact f,g reduced mod p   (vs tdom_fast oracle)
  2. CRT reconstruction of f,g matches the exact oracle integers
  3. a(n) = f*g matches known A133793 values
Only after these pass do we trust a reconstructed NEW term.
"""
import sys, subprocess, math

MOD_BIN = "./tdom_shard2"  # two-phase engine: scales to ~5.5x+ on 16 cores

# ---- pure-python primality (deterministic Miller-Rabin for < 2^64) ----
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
    """k distinct primes descending from start (odd)."""
    out = []; x = start | 1
    while len(out) < k:
        if is_prime(x): out.append(x)
        x -= 2
    return out

# a comfortable bank just under 2^62 (keeps vals[i]+v < 2^64 in the C code)
PRIME_BANK = primes_below((1 << 62) - 1, 64)

def crt(residues, moduli):
    """Reconstruct x with x = residues[i] mod moduli[i]. Moduli pairwise coprime."""
    x = 0; M = 1
    for r, m in zip(residues, moduli):
        # solve x + M*t == r (mod m)  -> t = (r - x) * inv(M) mod m
        g = M % m
        inv = pow(g, -1, m)
        t = ((r - x) * inv) % m
        x += M * t
        M *= m
    return x % M

def shardcap_for(n, nt):
    """Per-shard cap ~4x the per-shard peak state count (peak ~ 2^(0.7n))."""
    lgnt = max(0, (nt-1).bit_length())
    return max(14, int(0.7*n) + 3 - lgnt)

def run_mod(n, prime, nt=1, capbits=None):
    cb = capbits if capbits is not None else shardcap_for(n, nt)
    out = subprocess.run([MOD_BIN, str(n), str(prime), str(cb), str(nt)],
                         capture_output=True, text=True, timeout=100000)
    if out.returncode != 0:
        raise RuntimeError(f"engine failed n={n} p={prime}: {out.stderr.strip()}")
    fm, gm = out.stdout.split()
    return int(fm), int(gm)

def num_primes_for(n, safety=2):
    """Enough 62-bit primes so product > 2^(cells): a hard upper bound on f."""
    cells = (n*n + 1)//2                 # chooser cells (upper bound on log2 f)
    bits_per = 61                        # conservative bits per prime
    return math.ceil((cells + 1)/bits_per) + safety

def reconstruct(n, nt=1, verbose=True):
    k = num_primes_for(n)
    primes = PRIME_BANK[:k]
    fres, gres = [], []
    for p in primes:
        fm, gm = run_mod(n, p, nt)
        fres.append(fm); gres.append(gm)
    f = crt(fres, primes)
    g = crt(gres, primes)
    if verbose:
        print(f"  n={n}: used {k} primes, f has {len(str(f))} digits, "
              f"g has {len(str(g))} digits", flush=True)
    return f, g

def produce(n, paths=(1, 8), verbose=True):
    """Compute a(n) with a two-path check: reconstruct via two thread counts and
    require identical integers (guards against any threading/race defect). Even n
    must give a perfect square (f==g); we assert it. Returns (a, f, g)."""
    results = []
    for nt in paths:
        f, g = reconstruct(n, nt=nt, verbose=verbose)
        results.append((f, g))
        if verbose: print(f"  path NT={nt}: a has {len(str(f*g))} digits", flush=True)
    for (f, g) in results[1:]:
        if (f, g) != results[0]:
            raise RuntimeError(f"TWO-PATH DISAGREEMENT at n={n}: {results}")
    f, g = results[0]
    if (n*n) % 2 == 0 and f != g:
        raise RuntimeError(f"even-board square check FAILED at n={n}")
    return f*g, f, g

# known A133793 values (n: a(n))
KNOWN = {1:0, 2:9, 3:161, 4:11236, 5:3270375, 6:3416753209,
         7:13057656650476, 8:183641258024619409,
         9:9467975365082755623313}

if __name__ == "__main__":
    # validation mode: compare CRT reconstruction to exact oracle + known a(n)
    import tdom_fast
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    allok = True
    for n in range(3, nmax+1):
        # exact oracle
        ef = tdom_fast.cover_dp(n, 0)
        eg = tdom_fast.cover_dp(n, 1)
        f, g = reconstruct(n)
        okf = (f == ef); okg = (g == eg)
        a = f*g
        oka = (n not in KNOWN) or (a == KNOWN[n])
        tag = "OK" if (okf and okg and oka) else "MISMATCH"
        if not (okf and okg and oka): allok = False
        extra = ""
        if n in KNOWN: extra = f" known={KNOWN[n]} {'match' if a==KNOWN[n] else 'MISMATCH'}"
        print(f"n={n}: f {'ok' if okf else 'BAD'} g {'ok' if okg else 'BAD'} "
              f"a=f*g={a}{extra}  [{tag}]", flush=True)
    print("\nALL VALIDATIONS PASSED" if allok else "\n*** VALIDATION FAILURE ***")
