#!/usr/bin/env python3
"""
Fermat_HodgeClasses.py - Hodge (2,2) character-orbit census for Fermat fourfolds X_m^4, m <= LIMIT.

For each degree m it enumerates characters alpha = (a0..a5), a_i in 1..m-1, sum = 0 mod m, with
    sum_i ((t*a_i) mod m) = 3m   for EVERY t in U(m)          (rational Hodge class of type (2,2)),
groups them into orbits under S_6 x U(m) (multisets, Galois action), and classifies each orbit:
    pair      : contains a and -a            (reduces to a Hodge class on a surface)
    triples0  : splits into two triples, each summing to 0 mod m
    residual  : neither of the above
It reports how many residual orbits are primitive (gcd(a_0..a_5, m) = 1).

!! The 'pair' and 'triples0' tests are STANDARD textbook-style filters written by me. They are NOT
!! guaranteed to equal your dossier's filter. Check the m = 70 line against your own numbers
!! (you report 882 orbits and one surviving primitive orbit) before trusting other degrees.

Stability features: exact integer arithmetic only; per-degree result files so a crash or a closed
app resumes where it stopped; internal self-test against brute force; orbit-size cross-check.
Pure Python, no third-party packages.

Usage:   python3 Fermat_HodgeClasses.py                 (default LIMIT = 70)
         python3 Fermat_HodgeClasses.py 199             (up to m = 199; see runtime note)
         python3 Fermat_HodgeClasses.py 70 70           (just m = 70)
         python3 Fermat_HodgeClasses.py selftest
Runtime: grows like m^4. m = 70 takes seconds to minutes; the whole range to 199 can take hours on a
phone. It is resumable, so you can stop and rerun.
"""

import itertools
import json
import os
import sys
import time
from math import gcd, isqrt

OUT_DIR = "fermat_hodge_out"


# ----------------------------------------------------------------------------
# Mod-30 wheel sieve (standard; swap in your own prime engine here if you prefer)
# ----------------------------------------------------------------------------
def wheel_sieve(limit):
    if limit < 2:
        return []
    size = limit + 1
    sieve = bytearray(size)
    for base in range(0, size, 30):
        for r in (1, 7, 11, 13, 17, 19, 23, 29):
            n = base + r
            if 7 <= n < size:
                sieve[n] = 1
    for p in range(7, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes(len(range(p * p, size, p)))
    return [p for p in (2, 3, 5) if p <= limit] + [n for n in range(7, size) if sieve[n]]


PRIMES = wheel_sieve(200)


def factorize(m):
    out = {}
    for p in PRIMES:
        if p * p > m:
            break
        while m % p == 0:
            out[p] = out.get(p, 0) + 1
            m //= p
    if m > 1:
        out[m] = out.get(m, 0) + 1
    return out


def units(m):
    return [t for t in range(1, m) if gcd(t, m) == 1]


def divisors(m):
    return [d for d in range(1, m) if m % d == 0]


# ----------------------------------------------------------------------------
# Hodge test, enumeration, orbits
# ----------------------------------------------------------------------------
def is_hodge(tup, m, test_units):
    """test_units: units t with 1 < t < m/2 (t=1 enforced by the sum; -t equivalent to t)."""
    for t in test_units:
        s = 0
        for a in tup:
            s += (t * a) % m
        if s != 3 * m:
            return False
    return True


def gen_sorted(vals, k, total, start=0):
    """Non-decreasing k-tuples from sorted list vals with the given exact sum."""
    if k == 1:
        # find total in vals[start:]
        lo, hi = start, len(vals)
        while lo < hi:
            mid = (lo + hi) // 2
            if vals[mid] < total:
                lo = mid + 1
            else:
                hi = mid
        if lo < len(vals) and vals[lo] == total:
            yield (total,)
        return
    n = len(vals)
    for i in range(start, n):
        v = vals[i]
        if v * k > total:
            break
        if vals[-1] * (k - 1) < total - v:
            continue
        for rest in gen_sorted(vals, k - 1, total - v, i):
            yield (v,) + rest


def canon(tup, m, all_units):
    best = None
    for t in all_units:
        c = tuple(sorted((t * a) % m for a in tup))
        if best is None or c < best:
            best = c
    return best


def orbit_multisets(rep, m, all_units):
    return {tuple(sorted((t * a) % m for a in rep)) for t in all_units}


def perms_count(ms):
    from math import factorial
    out = factorial(len(ms))
    for _, grp in itertools.groupby(ms):
        out //= factorial(len(list(grp)))
    return out


def classify(rep, m):
    s = set(rep)
    for a in rep:
        b = (m - a) % m
        if b in s and (b != a or rep.count(a) >= 2):
            return "pair"
    idx = range(6)
    for comb in itertools.combinations(idx, 3):
        if 0 in comb:
            other = [i for i in idx if i not in comb]
            if sum(rep[i] for i in comb) % m == 0 and sum(rep[i] for i in other) % m == 0:
                return "triples0"
    return "residual"


def census(m):
    all_u = units(m)
    test_u = [t for t in all_u if 1 < t < m / 2]
    found = set()
    for g in divisors(m):
        vals = [b for b in range(1, m) if gcd(b, m) >= g]
        for rest in gen_sorted(vals, 5, 3 * m - g):
            tup = (g,) + rest
            if is_hodge(tup, m, test_u):
                found.add(canon(tup, m, all_u))
    # orbit-size bookkeeping (ordered tuples) for cross-checks
    total_ordered = 0
    for rep in found:
        for ms in orbit_multisets(rep, m, all_u):
            total_ordered += perms_count(ms)
    rows = []
    for rep in sorted(found):
        g = m
        for a in rep:
            g = gcd(g, a)
        rows.append({"rep": list(rep), "class": classify(rep, m), "primitive": g == 1})
    return rows, total_ordered


def brute_ordered_count(m):
    all_u = units(m)
    test_u = [t for t in all_u if t < m / 2]
    n = 0
    rng = range(1, m)
    for tup in itertools.product(rng, repeat=5):
        a5 = (-sum(tup)) % m
        if a5 == 0:
            continue
        full = tup + (a5,)
        if is_hodge(full, m, test_u) and sum(full) == 3 * m:
            n += 1
    return n


def selftest():
    for m in range(2, 13):
        rows, total = census(m)
        brute = brute_ordered_count(m)
        ok = "OK" if brute == total else "MISMATCH"
        print(f"selftest m={m:2d}: orbits={len(rows):3d} ordered={total:7d} brute={brute:7d} {ok}")
        if brute != total:
            raise SystemExit("self-test failed")
    print("self-test passed (orbit enumeration agrees with brute force for m = 2..12)")


def run(lo, hi):
    os.makedirs(OUT_DIR, exist_ok=True)
    print(f"{'m':>4} {'orbits':>8} {'pair':>8} {'triples0':>9} {'residual':>9} {'resid.primitive':>16} {'sec':>7}")
    summary = []
    for m in range(lo, hi + 1):
        path = os.path.join(OUT_DIR, f"m_{m:03d}.json")
        t0 = time.time()
        if os.path.exists(path):
            with open(path) as f:
                data = json.load(f)
            rows = data["rows"]
        else:
            rows, total = census(m)
            data = {"m": m, "ordered_total": total, "rows": rows}
            with open(path + ".tmp", "w") as f:
                json.dump(data, f)
            os.replace(path + ".tmp", path)
        cnt = {"pair": 0, "triples0": 0, "residual": 0}
        resid_prim = []
        for r in rows:
            cnt[r["class"]] += 1
            if r["class"] == "residual" and r["primitive"]:
                resid_prim.append(tuple(r["rep"]))
        print(f"{m:4d} {len(rows):8d} {cnt['pair']:8d} {cnt['triples0']:9d} {cnt['residual']:9d} "
              f"{len(resid_prim):16d} {time.time() - t0:7.1f}", flush=True)
        summary.append((m, resid_prim))
    print("\nResidual primitive orbits (candidates needing a real argument):")
    for m, lst in summary:
        for rep in lst:
            print(f"  m={m}: {rep}")


if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] == "selftest":
        selftest()
    else:
        if len(args) == 0:
            lo, hi = 2, 70
        elif len(args) == 1:
            lo, hi = 2, int(args[0])
        else:
            lo, hi = int(args[0]), int(args[1])
        run(lo, hi)
