import unittest

from Fermat70_CRT_Hunter_v16 import P, get_roots, nullspace
from Fermat70_matrix_candidates import ALPHA, enumerate_full_variable_matrices


class Fermat70HunterTests(unittest.TestCase):
    def test_primitive_70th_roots_are_complete(self):
        roots = get_roots()
        self.assertEqual(len(roots), 24)
        for root in roots:
            self.assertEqual(pow(root, 70, P), 1)
            for divisor in (2, 5, 7):
                self.assertNotEqual(pow(root, 70 // divisor, P), 1)

    def test_nullspace_row_swap_preserves_kernel(self):
        rows = [
            [1, 0, 0],
            [0, 0, 0],
            [0, 3, 6],
        ]
        basis = nullspace(rows)
        self.assertEqual(len(basis), 1)
        for vector in basis:
            for row in rows:
                self.assertEqual(sum(a * b for a, b in zip(row, vector)) % P, 0)

    def test_matrix_candidate_counts_match_their_filters(self):
        self.assertEqual(len(enumerate_full_variable_matrices()), 17)
        self.assertEqual(len(enumerate_full_variable_matrices("nondivisible")), 13)
        self.assertEqual(len(enumerate_full_variable_matrices("divisible")), 0)

    def test_nonzero_70th_power_image_in_f281(self):
        self.assertEqual(
            {pow(value, 70, P) for value in range(1, P)},
            {1, 53, 228, 280},
        )

    def test_enumerated_columns_share_weight_shift_and_full_support(self):
        for shift, columns in enumerate_full_variable_matrices():
            used_variables = set()
            for top, bottom in columns:
                self.assertEqual(
                    (
                        sum(a * e for a, e in zip(ALPHA, top))
                        - sum(a * e for a, e in zip(ALPHA, bottom))
                    ) % 70,
                    shift,
                )
                used_variables.update(
                    index for monomial in (top, bottom)
                    for index, exponent in enumerate(monomial) if exponent
                )
            self.assertEqual(used_variables, set(range(6)))


if __name__ == "__main__":
    unittest.main()
