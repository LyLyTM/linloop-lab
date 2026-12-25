import random
import unittest
from fractions import Fraction
from itertools import combinations, product

from linloop.core import (
    adjacency_masks, affine_loop, branching_countdown_runs, classify,
    countdown, countdown_no_guard, cycle_from_masks, cycle_witness,
    exponential_escape, farkas_best, farkas_best_enum, half_integer_vacuous,
    inconsistent, is_transition, longest_run_from_masks, one_step_dead,
    ranking_cert, ray_witness, strengthen, unroll_inconsistent,
)


class FarkasTest(unittest.TestCase):
    def test_simplex_matches_enumeration_oracle(self):
        rng = random.Random(7)
        for _ in range(300):
            k = rng.randint(1, 5)
            n = rng.randint(1, 4)
            mat = [tuple(rng.randint(-2, 2) for _ in range(n)) for _ in range(k)]
            c = [rng.randint(-2, 2) for _ in range(k)]
            target = tuple(rng.randint(-2, 2) for _ in range(n))
            self.assertEqual(farkas_best(mat, c, target),
                             farkas_best_enum(mat, c, target))

    def test_infeasible_rows_give_inf(self):
        rows = (((1,), (0,), 1), ((-1,), (0,), 1))
        self.assertTrue(inconsistent(rows, 1))

    def test_decrease_only_needs_positive(self):
        # x + x' <= 1 and x' - x >= 1/2 (2x' - 2x >= 1): ranking -x
        # decreases by >= 1/2 rationally, hence >= 1 over the integers.
        rows = (((-1,), (-1,), -1), ((-2,), (2,), 1))
        cert = ranking_cert(rows, 1)
        self.assertIsNotNone(cert)
        self.assertEqual(cert[0], (-1,))
        self.assertEqual(cert[1], Fraction(1, 2))


class FamiliesTest(unittest.TestCase):
    def test_countdown_ranking(self):
        label, witness = classify(countdown(), 1, box_radius=6)
        self.assertEqual(label, "ranking")
        self.assertEqual(witness[0], (1,))

    def test_countdown_without_guard_is_ray(self):
        label, (x0, v) = classify(countdown_no_guard(), 1, box_radius=6)
        self.assertEqual(label, "ray")
        self.assertLess(v[0], 0)
        for t in range(5):
            self.assertTrue(is_transition(countdown_no_guard(),
                                          (x0[0] + t * v[0],),
                                          (x0[0] + (t + 1) * v[0],)))

    def test_exponential_escape_unknown_but_run_exists(self):
        rows = exponential_escape()
        self.assertEqual(classify(rows, 1, box_radius=6)[0], "unknown")
        x = 0
        for _ in range(10):  # explicit infinite run x -> 2x+1
            self.assertTrue(is_transition(rows, (x,), (2 * x + 1,)))
            x = 2 * x + 1

    def test_one_step_dead_unroll2_no_ranking(self):
        rows = one_step_dead()
        self.assertIsNone(ranking_cert(rows, 1))
        self.assertTrue(unroll_inconsistent(rows, 1, 2))
        self.assertFalse(unroll_inconsistent(rows, 1, 1))
        # every successor is a dead end, width grows with -x
        for x0 in (0, -5, -20):
            succ = [xp for xp in range(-50, 51)
                    if is_transition(rows, (x0,), (xp,))]
            self.assertEqual(len(succ), 1 - x0)
            for xp in succ:
                self.assertFalse(any(is_transition(rows, (xp,), (y,))
                                     for y in range(-50, 51)))

    def test_half_integer_vacuous_only_over_integers(self):
        rows = half_integer_vacuous()
        self.assertFalse(inconsistent(rows, 1))       # x = 1/2 works
        self.assertTrue(inconsistent(strengthen(rows), 1))
        self.assertEqual(classify(rows, 1)[0], "vacuous-int")

    def test_fibonacci_guard_unknown_but_run_exists(self):
        rows = affine_loop(((1, 1), (1, 0)), (0, 0),
                           guards=[((1, 0), 1), ((0, 1), 0)])
        self.assertEqual(classify(rows, 2, box_radius=4)[0], "unknown")
        x, y = 1, 0
        for _ in range(12):
            self.assertTrue(is_transition(rows, (x, y), (x + y, x)))
            x, y = x + y, x

    def test_rotation_cycle(self):
        rows = affine_loop(((0, -1), (1, 0)), (0, 0))
        cyc = cycle_witness(rows, 2, 3)
        self.assertIsNotNone(cyc)
        for i in range(len(cyc)):
            self.assertTrue(is_transition(rows, cyc[i], cyc[(i + 1) % len(cyc)]))

    def test_homogeneous_affine_always_has_fixed_point(self):
        for entries in product((-1, 0, 1), repeat=4):
            mat = ((entries[0], entries[1]), (entries[2], entries[3]))
            rows = affine_loop(mat, (0, 0))
            self.assertTrue(is_transition(rows, (0, 0), (0, 0)))

    def test_lexicographic_ranking_grid_limit(self):
        def loop(m):
            return (((1, 0), (0, 0), 0), ((0, 1), (0, 0), 0),
                    ((1, 0), (-1, 0), 0), ((m, 1), (-m, -1), 1))
        self.assertEqual(classify(loop(2), 2, box_radius=3)[0], "ranking")
        # w = (3, 1) is a valid ranking but outside the searched grid
        self.assertEqual(classify(loop(3), 2, box_radius=3)[0], "unknown")

    def test_branching_countdown_runs(self):
        self.assertEqual([branching_countdown_runs(n) for n in range(1, 9)],
                         [1, 2, 4, 8, 16, 32, 64, 128])


class CensusTest(unittest.TestCase):
    def test_single_row_d2_only_vacuous_terminates(self):
        # k=1: cycle=234, ray=8, vacuous=1 over all 243 rows; in
        # particular no single row has a ranking certificate.
        rows2 = [(a, b, c) for a in product((-1, 0, 1), repeat=2)
                 for b in product((-1, 0, 1), repeat=2) for c in (-1, 0, 1)]
        labels = {}
        for r in rows2:
            label, _ = classify((r,), 2, box_radius=2)
            labels[label] = labels.get(label, 0) + 1
        self.assertEqual(labels, {"cycle": 234, "ray": 8, "vacuous": 1})

    def test_certificates_mutually_exclusive_sample(self):
        # A loop with a ranking certificate has no cycle and no ray.
        rows1 = [((a,), (b,), c) for a in range(-2, 3) for b in range(-2, 3)
                 for c in range(-2, 3)]
        checked = 0
        for rows in combinations(rows1, 2):
            if ranking_cert(rows, 1) is not None:
                checked += 1
                self.assertIsNone(cycle_witness(rows, 1, 8))
                self.assertIsNone(ray_witness(rows, 1))
        self.assertGreater(checked, 500)

    def test_box_acyclic_does_not_imply_termination(self):
        rows = countdown_no_guard()
        states, adj = adjacency_masks(rows, 1, 3)
        self.assertIsNone(cycle_from_masks(adj))
        self.assertEqual(longest_run_from_masks(adj), 6)
        self.assertIsNotNone(ray_witness(rows, 1))

    def test_strengthen_rounds_up(self):
        self.assertEqual(strengthen((((0,), (2,), 1),)), (((0,), (2,), 2),))
        self.assertEqual(strengthen((((2,), (2,), -3),)), (((2,), (2,), -2),))
        self.assertEqual(strengthen((((1,), (2,), 1),)), (((1,), (2,), 1),))


if __name__ == "__main__":
    unittest.main()
