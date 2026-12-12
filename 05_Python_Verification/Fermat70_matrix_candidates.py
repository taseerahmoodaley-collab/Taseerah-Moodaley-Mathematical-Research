"""Exhaustively enumerate full-variable monomial 2x3 matrix candidates.

This checks only the combinatorial weight-shift conditions. It does not test
whether a rank-one locus is contained in the Fermat hypersurface.
"""

from collections import defaultdict
from itertools import combinations, combinations_with_replacement

N = 70
ALPHA = (1, 20, 24, 42, 61, 62)
VARIABLE_COUNT = len(ALPHA)

Monomial = tuple[int, ...]
Column = tuple[Monomial, Monomial]
MatrixColumns = tuple[Column, Column, Column]


def monomials_of_degree(degree: int) -> list[Monomial]:
    return [
        tuple(combo.count(index) for index in range(VARIABLE_COUNT))
        for combo in combinations_with_replacement(range(VARIABLE_COUNT), degree)
    ]


def weight(monomial: Monomial) -> int:
    return sum(exponent * alpha for exponent, alpha in zip(monomial, ALPHA)) % N


def enumerate_full_variable_matrices(
    divisibility: str = "all",
) -> list[tuple[int, MatrixColumns]]:
    """Return canonical column triples with a common weight shift.

    ``divisibility`` can be ``"all"``, ``"divisible"``, or
    ``"nondivisible"``. Divisible means the degree-one bottom monomial
    divides the degree-two top monomial coordinatewise.
    """
    if divisibility not in {"all", "divisible", "nondivisible"}:
        raise ValueError(f"Unknown divisibility filter: {divisibility}")

    columns_by_shift: dict[int, list[Column]] = defaultdict(list)
    for top in monomials_of_degree(2):
        for bottom in monomials_of_degree(1):
            is_divisible = all(top_exp >= bottom_exp for top_exp, bottom_exp in zip(top, bottom))
            if divisibility == "divisible" and not is_divisible:
                continue
            if divisibility == "nondivisible" and is_divisible:
                continue
            shift = (weight(top) - weight(bottom)) % N
            columns_by_shift[shift].append((top, bottom))

    matrices = []
    for shift, columns in sorted(columns_by_shift.items()):
        for triple in combinations(columns, 3):
            used_variables = {
                index
                for column in triple
                for monomial in column
                for index, exponent in enumerate(monomial)
                if exponent
            }
            if len(used_variables) == VARIABLE_COUNT:
                matrices.append((shift, triple))
    return matrices


def main() -> None:
    for restriction in ("all", "divisible", "nondivisible"):
        matrices = enumerate_full_variable_matrices(restriction)
        print(f"{restriction}: {len(matrices)} full-variable candidates")
    print("Counts are combinatorial enumeration only, not a geometric obstruction.")


if __name__ == "__main__":
    main()
