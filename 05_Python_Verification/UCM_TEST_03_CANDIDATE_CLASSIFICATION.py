
"""
UCM TEST 03 — CANDIDATE CLASSIFICATION
Version: 1.0

Purpose:
Distinguish between:
1. A Mersenne number with a verified prime factor.
2. A candidate with no factor found in the tested range.
3. A Mersenne number proven prime by Lucas-Lehmer.

This is an independent test. It does not modify UCM V15.0.
"""

from datetime import datetime, timezone
import sys


# ------------------------------------------------------------
# 1. DETERMINISTIC MILLER-RABIN PRIMALITY TEST
# Valid for integers below 2**64.
# ------------------------------------------------------------

MR_LIMIT = 2**64

def is_prime_64(n):
    if not isinstance(n, int) or isinstance(n, bool):
        return False

    if n < 2 or n >= MR_LIMIT:
        return False

    small_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)

    for prime in small_primes:
        if n == prime:
            return True
        if n % prime == 0:
            return False

    d = n - 1
    s = 0

    while d % 2 == 0:
        d //= 2
        s += 1

    bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

    for base in bases:
        a = base % n

        if a == 0:
            continue

        x = pow(a, d, n)

        if x == 1 or x == n - 1:
            continue

        passed = False

        for _ in range(s - 1):
            x = pow(x, 2, n)

            if x == n - 1:
                passed = True
                break

        if not passed:
            return False

    return True


# ------------------------------------------------------------
# 2. EXPONENT VALIDATION
# ------------------------------------------------------------

def validate_exponent(p):
    if not isinstance(p, int) or isinstance(p, bool):
        raise ValueError("Exponent must be an integer.")

    if p < 2 or not is_prime_64(p):
        raise ValueError("Mersenne exponent must be prime.")

    return True


# ------------------------------------------------------------
# 3. FACTOR VERIFICATION
# ------------------------------------------------------------

def verify_factor(p, k, q):
    validate_exponent(p)

    if not isinstance(k, int) or isinstance(k, bool) or k <= 0:
        return False

    if not isinstance(q, int) or isinstance(q, bool):
        return False

    if q != 2 * k * p + 1:
        return False

    if not is_prime_64(q):
        return False

    if pow(2, p, q) != 1:
        return False

    return True


# ------------------------------------------------------------
# 4. BOUNDED FACTOR SEARCH
# ------------------------------------------------------------

def search_factors(p, k_min, k_max):
    validate_exponent(p)

    if k_min < 1 or k_max < k_min:
        raise ValueError("Invalid factor-search range.")

    found = []

    for k in range(k_min, k_max + 1):
        q = 2 * k * p + 1

        if q >= MR_LIMIT:
            continue

        if verify_factor(p, k, q):
            found.append((k, q))

    return found


# ------------------------------------------------------------
# 5. LUCAS-LEHMER PRIMALITY TEST
# ------------------------------------------------------------

def lucas_lehmer(p):
    validate_exponent(p)

    if p == 2:
        return True

    M = (1 << p) - 1
    s = 4

    for _ in range(p - 2):
        s = (s * s - 2) % M

    return s == 0


# ------------------------------------------------------------
# 6. CANDIDATE CLASSIFICATION
# ------------------------------------------------------------

def classify_candidate(p, factors=None, run_lucas_lehmer=False):
    validate_exponent(p)

    if factors is None:
        factors = []

    verified_factors = []

    for k, q in factors:
        if not verify_factor(p, k, q):
            raise ValueError(
                f"Invalid factor supplied: p={p}, k={k}, q={q}"
            )

        verified_factors.append((k, q))

    if verified_factors:
        return {
            "classification": "COMPOSITE_FACTOR_FOUND",
            "verified_factors": verified_factors
        }

    if run_lucas_lehmer:
        if lucas_lehmer(p):
            return {
                "classification": "PROVEN_PRIME",
                "verified_factors": []
            }

        return {
            "classification": "COMPOSITE_LUCAS_LEHMER_FAILED",
            "verified_factors": []
        }

    return {
        "classification": "UNRESOLVED_NO_FACTOR_IN_RANGE",
        "verified_factors": []
    }


# ------------------------------------------------------------
# 7. TEST EXECUTION
# ------------------------------------------------------------

def main():
    failures = 0

    print("=" * 65)
    print("UCM TEST 03")
    print("INDEPENDENT CANDIDATE CLASSIFICATION")
    print("=" * 65)

    print("Execution UTC:", datetime.now(timezone.utc).isoformat())
    print("Python:", sys.version.split()[0])

    # TEST 3A: Known Mersenne prime — p=3, M3=7
    print("\n[TEST 3A] Confirm a proven Mersenne prime")

    result = classify_candidate(3, run_lucas_lehmer=True)

    expected = "PROVEN_PRIME"

    if result["classification"] == expected:
        print("PASS:", result["classification"])
    else:
        print("FAIL:", result)
        failures += 1

    # TEST 3B: Known composite — p=11, M11=2047=23*89
    print("\n[TEST 3B] Confirm composite through verified factor")

    factors = search_factors(11, 1, 1)
    result = classify_candidate(11, factors=factors)

    expected = "COMPOSITE_FACTOR_FOUND"

    if result["classification"] == expected and (1, 23) in factors:
        print("PASS:", result["classification"])
        print("Verified factor:", factors)
    else:
        print("FAIL:", result)
        failures += 1

    # TEST 3C: No factor found in a limited range.
    # This must NOT be classified as prime.
    print("\n[TEST 3C] No factor found — classify as unresolved")

    factors = search_factors(13, 1, 5)
    result = classify_candidate(13, factors=factors)

    expected = "UNRESOLVED_NO_FACTOR_IN_RANGE"

    if result["classification"] == expected and not factors:
        print("PASS:", result["classification"])
        print("Search range: k=1 to 5")
        print("No primality claim made.")
    else:
        print("FAIL:", result)
        failures += 1

    # TEST 3D: Same candidate, now tested by Lucas-Lehmer.
    # M13=8191 is prime.
    print("\n[TEST 3D] Prove the candidate using Lucas-Lehmer")

    result = classify_candidate(13, run_lucas_lehmer=True)

    expected = "PROVEN_PRIME"

    if result["classification"] == expected:
        print("PASS:", result["classification"])
    else:
        print("FAIL:", result)
        failures += 1

    # TEST 3E: Lucas-Lehmer failure identifies a composite.
    # M11=2047 is composite.
    print("\n[TEST 3E] Lucas-Lehmer rejection of a composite")

    result = classify_candidate(11, run_lucas_lehmer=True)

    expected = "COMPOSITE_LUCAS_LEHMER_FAILED"

    if result["classification"] == expected:
        print("PASS:", result["classification"])
    else:
        print("FAIL:", result)
        failures += 1

    # TEST 3F: Reject an invalid factor claim.
    print("\n[TEST 3F] Reject an invalid factor claim")

    try:
        classify_candidate(11, factors=[(3, 67)])
        print("FAIL: Invalid factor was accepted.")
        failures += 1

    except ValueError:
        print("PASS: Invalid factor claim rejected.")

    # TEST 3G: Reject a composite exponent.
    print("\n[TEST 3G] Reject composite exponent")

    try:
        classify_candidate(9)
        print("FAIL: Composite exponent was accepted.")
        failures += 1

    except ValueError:
        print("PASS: Composite exponent rejected.")

    # FINAL RESULT
    print("\n" + "=" * 65)
    print("UCM TEST 03 — FINAL RESULT")
    print("=" * 65)

    print("Classification tests: 7")
    print("Failures:", failures)

    if failures == 0:
        print("\nSTATUS: PASS")
    else:
        print("\nSTATUS: FAIL")

    print("\nClassification rules:")
    print("Verified factor found = COMPOSITE.")
    print("No factor in range = UNRESOLVED.")
    print("Lucas-Lehmer passes = PROVEN PRIME.")
    print("Lucas-Lehmer fails = COMPOSITE.")

    print("\nSCIENTIFIC SCOPE: Candidate classification only.")
    print("=" * 65)


if __name__ == "__main__":
    main()
