#!/usr/bin/env python3
"""Exploratory Fermat-70 finite-field slice search.

The randomized candidate search and finite-field slices are diagnostics only;
they do not prove existence or nonexistence of complex subvarieties.
"""

import random
import time
from collections import defaultdict
from itertools import combinations_with_replacement

N, P = 70, 281
ALPHA = (1, 20, 24, 42, 61, 62)
SPIKE_WEIGHTS = [10, 14, 36, 42, 56, 65, 68]


def get_roots():
    return sorted(
        z for z in range(2, P)
        if pow(z, N, P) == 1
        and all(pow(z, N // d, P) != 1 for d in (2, 5, 7))
    )


def get_buckets(deg):
    buckets = defaultdict(list)
    for combo in combinations_with_replacement(range(6), deg):
        monomial = tuple(combo.count(i) for i in range(6))
        weight = sum(e * a for e, a in zip(monomial, ALPHA)) % N
        if weight in SPIKE_WEIGHTS:
            buckets[weight].append(monomial)

    result = {}
    for weight, monomials in buckets.items():
        grouped = defaultdict(list)
        for monomial in monomials:
            grouped[
                (
                    monomial[3] + monomial[4],
                    monomial[1] + monomial[4],
                    monomial[2],
                    monomial[5],
                )
            ].append(monomial[4])
        exponents = list(grouped)
        common = tuple(min(exponent[i] for exponent in exponents) for i in range(4))
        result[weight] = [
            (
                tuple(exponent[i] - common[i] for i in range(4)),
                grouped[exponent],
            )
            for exponent in exponents
        ]
    return result


def harvest(z1, count=400, seed=70):
    rng = random.Random(seed)
    powers = defaultdict(list)
    z1_70 = pow(z1, N, P)
    for x in range(1, P):
        powers[pow(x, N, P)].append(x)

    power_values = list(powers)
    points, seen, tries = [], set(), 0
    while len(points) < count and tries < count * 50:
        tries += 1
        rv, rt, rx2 = (rng.choice(power_values) for _ in range(3))
        required = (-(1 + rt + rx2 + rv + z1_70 * rv * rt)) % P
        if required in powers:
            point = (
                rng.choice(powers[rv]),
                rng.choice(powers[rt]),
                rng.choice(powers[rx2]),
                rng.choice(powers[required]),
            )
            if point not in seen:
                seen.add(point)
                points.append(point)
    return points


def nullspace(rows):
    row_count, column_count = len(rows), len(rows[0])
    matrix = [[value % P for value in row] for row in rows]
    pivots, pivot_row = {}, 0

    for column in range(column_count):
        if pivot_row >= row_count:
            break
        selected = next(
            (i for i in range(pivot_row, row_count) if matrix[i][column] != 0),
            None,
        )
        if selected is None:
            continue

        matrix[pivot_row], matrix[selected] = matrix[selected], matrix[pivot_row]
        inverse = pow(matrix[pivot_row][column], P - 2, P)
        matrix[pivot_row] = [(value * inverse) % P for value in matrix[pivot_row]]
        for i in range(row_count):
            if i != pivot_row and matrix[i][column] != 0:
                factor = matrix[i][column]
                matrix[i] = [
                    (matrix[i][j] - factor * matrix[pivot_row][j]) % P
                    for j in range(column_count)
                ]
        pivots[column] = pivot_row
        pivot_row += 1

    free_columns = [column for column in range(column_count) if column not in pivots]
    basis = []
    for free_column in free_columns:
        vector = [0] * column_count
        vector[free_column] = 1
        for pivot_column, row in pivots.items():
            vector[pivot_column] = (-matrix[row][free_column]) % P
        basis.append(vector)
    return basis


def audit_surface(tc_left, tc_right, z1, rng, slices=15):
    z1_70 = pow(z1, N, P)
    common_points = satisfied_points = vertical_fibers = vertical_leaks = 0

    for _ in range(slices):
        v_value = rng.randint(1, P - 1)
        t_value = rng.randint(1, P - 1)
        slice_left, slice_right = defaultdict(int), defaultdict(int)
        for coefficient, exponents, phase in tc_left:
            key = (exponents[2], exponents[3])
            value = (
                coefficient
                * phase
                * pow(v_value, exponents[0], P)
                * pow(t_value, exponents[1], P)
            ) % P
            slice_left[key] = (slice_left[key] + value) % P
        for coefficient, exponents, phase in tc_right:
            key = (exponents[2], exponents[3])
            value = (
                coefficient
                * phase
                * pow(v_value, exponents[0], P)
                * pow(t_value, exponents[1], P)
            ) % P
            slice_right[key] = (slice_right[key] + value) % P

        base = (
            1
            + pow(t_value, N, P)
            + pow(v_value, N, P)
            + z1_70 * pow(v_value * t_value, N, P)
        ) % P

        for x2 in range(1, P):
            poly_left, poly_right = {}, {}
            for (e2, e5), coefficient in slice_left.items():
                if coefficient:
                    poly_left[e5] = (
                        poly_left.get(e5, 0) + coefficient * pow(x2, e2, P)
                    ) % P
            for (e2, e5), coefficient in slice_right.items():
                if coefficient:
                    poly_right[e5] = (
                        poly_right.get(e5, 0) + coefficient * pow(x2, e2, P)
                    ) % P

            poly_left = {k: v for k, v in poly_left.items() if v != 0}
            poly_right = {k: v for k, v in poly_right.items() if v != 0}

            if not poly_left and not poly_right:
                vertical_fibers += 1
                if all(
                    (base + pow(x2, N, P) + pow(x5, N, P)) % P == 0
                    for x5 in range(1, P)
                ):
                    return (
                        common_points,
                        satisfied_points,
                        vertical_fibers,
                        vertical_leaks + 1,
                        True,
                    )
                continue

            if not poly_left or not poly_right:
                active = poly_right if not poly_left else poly_left
                if max(active) >= 1:
                    for x5 in range(1, P):
                        if sum(
                            coefficient * pow(x5, exponent, P)
                            for exponent, coefficient in active.items()
                        ) % P == 0:
                            common_points += 1
                            if (
                                base + pow(x2, N, P) + pow(x5, N, P)
                            ) % P == 0:
                                satisfied_points += 1
                            else:
                                return (
                                    common_points,
                                    satisfied_points,
                                    vertical_fibers,
                                    vertical_leaks,
                                    False,
                                )
                continue

            dividend, divisor = poly_left, poly_right
            while divisor:
                degree_a, degree_b = max(dividend), max(divisor)
                if degree_a < degree_b:
                    dividend, divisor = divisor, dividend
                    degree_a, degree_b = degree_b, degree_a
                inverse = pow(divisor[degree_b], P - 2, P)
                while dividend and max(dividend) >= degree_b:
                    degree = max(dividend)
                    shift = degree - degree_b
                    scale = dividend[degree] * inverse % P
                    for exponent, value in divisor.items():
                        new_exponent = exponent + shift
                        dividend[new_exponent] = (
                            dividend.get(new_exponent, 0) - scale * value
                        ) % P
                        if dividend[new_exponent] == 0:
                            del dividend[new_exponent]
                dividend, divisor = divisor, dividend

            if dividend and max(dividend) >= 1:
                for x5 in range(1, P):
                    if sum(
                        coefficient * pow(x5, exponent, P)
                        for exponent, coefficient in dividend.items()
                    ) % P == 0:
                        common_points += 1
                        if (base + pow(x2, N, P) + pow(x5, N, P)) % P == 0:
                            satisfied_points += 1
                        else:
                            return (
                                common_points,
                                satisfied_points,
                                vertical_fibers,
                                vertical_leaks,
                                False,
                            )

    return (
        common_points,
        satisfied_points,
        vertical_fibers,
        vertical_leaks,
        common_points >= 4 and satisfied_points == common_points,
    )


def main():
    start = time.time()
    buckets = get_buckets(7)
    roots = get_roots()
    print(
        f"Fermat70 v16 exploratory finite-field scan | "
        f"{len(roots)} primitive roots: {roots}\n",
        flush=True,
    )

    total_tested = total_hits = total_vertical_fibers = total_vertical_leaks = 0
    for index, z1 in enumerate(roots, 1):
        rng = random.Random(70 + z1)
        points = harvest(z1, 400, 70 + z1)
        tops = {}
        for weight in sorted(buckets):
            terms = buckets[weight]
            column_count = len(terms)
            phases = [
                sum(pow(z1, e4, P) for e4 in e4s) % P
                for _, e4s in terms
            ]
            evaluations = [
                [
                    (
                        phases[i]
                        * pow(point[0], terms[i][0][0], P)
                        * pow(point[1], terms[i][0][1], P)
                        * pow(point[2], terms[i][0][2], P)
                        * pow(point[3], terms[i][0][3], P)
                    ) % P
                    for i in range(column_count)
                ]
                for point in points
            ]
            found = {}
            for _ in range(350):
                kernel = nullspace(rng.sample(evaluations, column_count - 1))
                if len(kernel) != 1 or sum(value != 0 for value in kernel[0]) < 4:
                    continue
                first_nonzero = next(value for value in kernel[0] if value != 0)
                inverse = pow(first_nonzero, P - 2, P)
                normalized = tuple(value * inverse % P for value in kernel[0])
                if normalized in found:
                    continue
                zero_indices = {
                    k
                    for k, row in enumerate(evaluations)
                    if sum(a * b for a, b in zip(normalized, row)) % P == 0
                }
                if len(zero_indices) - (column_count - 1) >= 6:
                    terms_for_candidate = [
                        (normalized[i], terms[i][0], phases[i])
                        for i in range(column_count)
                        if normalized[i] != 0
                    ]
                    found[normalized] = (zero_indices, terms_for_candidate)
            tops[weight] = list(found.values())

        weights = [weight for weight in sorted(tops) if tops[weight]]
        root_tested = root_hits = root_vertical_fibers = 0
        for i in range(len(weights)):
            for j in range(i + 1, len(weights)):
                for zero_left, terms_left in tops[weights[i]]:
                    for zero_right, terms_right in tops[weights[j]]:
                        if len(zero_left & zero_right) >= 2:
                            root_tested += 1
                            total_tested += 1
                            common, satisfied, fibers, leaks, hit = audit_surface(
                                terms_left, terms_right, z1, rng
                            )
                            root_vertical_fibers += fibers
                            total_vertical_fibers += fibers
                            total_vertical_leaks += leaks
                            if hit:
                                root_hits += 1
                                total_hits += 1
                                print(
                                    f"[HIT] z1={z1} "
                                    f"(W{weights[i]:02d},W{weights[j]:02d}) "
                                    f"pts={common} f70={satisfied}",
                                    flush=True,
                                )
        print(
            f"[{index:02d}/{len(roots)}] z1={z1:3d} | "
            f"Spikes:{sum(len(values) for values in tops.values()):2d} | "
            f"Overlaps:{root_tested:2d} | "
            f"P0_Fib:{root_vertical_fibers:3d} | Hits:{root_hits}",
            flush=True,
        )

    print(
        f"\nDONE v16 ({time.time() - start:.2f}s) | "
        f"Overlaps:{total_tested} | P0_Fib:{total_vertical_fibers} "
        f"(Leaks:{total_vertical_leaks}) | Hits:{total_hits}",
        flush=True,
    )


if __name__ == "__main__":
    main()
