import itertools
import random
import unittest

from weightehrhartlab.core import (
    COUNTEREXAMPLE_FORM, COUNTEREXAMPLE_VERTS, L_from_h, box_h_star,
    census_random, classic_h_star, det_int, h_from_L, h_matrices,
    h_star_weighted, is_psd_exact, parallelepiped_points, principal_minors,
    psd_failures, reeve_simplex, row_hnf, standard_simplex,
    weighted_L_brute,
)


class TestAlgebra(unittest.TestCase):
    def test_det(self):
        self.assertEqual(det_int([[2, 1], [1, 3]]), 5)
        self.assertEqual(det_int([[0, 1], [1, 0]]), -1)
        self.assertEqual(det_int([[5]]), 5)

    def test_row_hnf_triangular_positive_diag(self):
        H = row_hnf([[2, 4], [6, 8]])
        self.assertEqual(H[1][0], 0)
        self.assertGreater(H[0][0], 0)
        self.assertGreater(H[1][1], 0)
        self.assertEqual(H[0][0] * H[1][1], abs(det_int([[2, 4], [6, 8]])))

    def test_principal_minors_psd(self):
        self.assertTrue(is_psd_exact([[2, 1], [1, 2]]))
        self.assertTrue(is_psd_exact([[1, 1], [1, 1]]))   # singular PSD
        self.assertFalse(is_psd_exact([[1, 2], [2, 1]]))
        # leading minors >= 0 is not enough: a principal minor is negative
        self.assertFalse(is_psd_exact([[0, 0], [0, -1]]))
        self.assertIn(-3, principal_minors([[1, 2], [2, 1]]))


class TestParallelepiped(unittest.TestCase):
    def test_count_equals_normalized_volume(self):
        rng = random.Random(1)
        for d in (2, 3, 4):
            for _ in range(30):
                verts = [tuple(rng.randint(0, 4) for _ in range(d))
                         for _ in range(d + 1)]
                r = parallelepiped_points(verts)
                if r is None:
                    continue
                pts, det = r
                self.assertEqual(len(pts), abs(det))
                self.assertEqual(len(set(pts)), len(pts))
                self.assertIn(((0,) * d, 0), pts)
                self.assertTrue(all(0 <= h <= d for _, h in pts))

    def test_degenerate(self):
        self.assertIsNone(parallelepiped_points([(0, 0), (1, 1), (2, 2)]))
        self.assertIsNone(h_star_weighted([(0, 0), (1, 1), (2, 2)], (1, 0)))

    def test_classic_h_star_sums_to_volume(self):
        rng = random.Random(2)
        for d in (3, 4):
            for _ in range(30):
                verts = [tuple(rng.randint(0, 5) for _ in range(d))
                         for _ in range(d + 1)]
                r = parallelepiped_points(verts)
                if r is None:
                    continue
                self.assertEqual(sum(classic_h_star(verts)), abs(r[1]))
                self.assertEqual(classic_h_star(verts)[0], 1)


class TestWeightedHStar(unittest.TestCase):
    def test_standard_simplex_formula(self):
        for d in range(1, 7):
            form = tuple(range(1, d + 1))
            h = h_star_weighted(standard_simplex(d), form)
            expect = [0] * (d + 3)
            expect[1] = sum(v * v for v in form)
            expect[2] = sum(form) ** 2
            self.assertEqual(h, expect)

    def test_matches_brute_L(self):
        rng = random.Random(3)
        for d in (2, 3, 4):
            for _ in range(25):
                verts = [tuple(rng.randint(0, 3) for _ in range(d))
                         for _ in range(d + 1)]
                form = tuple(rng.randint(-2, 2) for _ in range(d))
                c = rng.randint(-1, 1)
                h = h_star_weighted(verts, form, c=c)
                if h is None:
                    continue
                for t in range(8):
                    self.assertEqual(L_from_h(h, d, t),
                                     weighted_L_brute(verts, t, form, c=c))

    def test_h_from_L_roundtrip(self):
        verts = COUNTEREXAMPLE_VERTS
        L = [weighted_L_brute(verts, t, COUNTEREXAMPLE_FORM)
             for t in range(7)]
        self.assertEqual(L, [0, 1997, 23565, 122963, 438741, 1243844,
                             3014214])
        self.assertEqual(h_from_L(L, 4),
                         h_star_weighted(verts, COUNTEREXAMPLE_FORM))

    def test_counterexample_negative(self):
        h = h_star_weighted(COUNTEREXAMPLE_VERTS, COUNTEREXAMPLE_FORM)
        self.assertEqual(h, [0, 1997, 9586, -55, 2970, 0, 0])
        self.assertEqual(psd_failures(COUNTEREXAMPLE_VERTS), [3])
        self.assertEqual(classic_h_star(COUNTEREXAMPLE_VERTS),
                         [1, 5, 5, 0, 0])

    def test_h_matrices_quadratic_form(self):
        rng = random.Random(4)
        for d in (3, 4):
            for _ in range(20):
                verts = [tuple(rng.randint(0, 4) for _ in range(d))
                         for _ in range(d + 1)]
                H = h_matrices(verts)
                if H is None:
                    continue
                form = tuple(rng.randint(-3, 3) for _ in range(d))
                h = h_star_weighted(verts, form)
                for k, M in enumerate(H):
                    val = sum(form[i] * M[i][j] * form[j]
                              for i in range(d) for j in range(d))
                    self.assertEqual(val, h[k])

    def test_form_scaling(self):
        verts = COUNTEREXAMPLE_VERTS
        h1 = h_star_weighted(verts, COUNTEREXAMPLE_FORM)
        h3 = h_star_weighted(verts,
                             tuple(3 * v for v in COUNTEREXAMPLE_FORM))
        self.assertEqual(h3, [9 * v for v in h1])

    def test_affine_shift_can_go_negative_in_3d(self):
        # homogeneous (c=0) is essential: c<0 breaks even the standard simplex
        h = h_star_weighted(standard_simplex(3), (1, 1, 1), c=-1)
        self.assertEqual(h, [1, -5, 16, 0, 0, 0])

    def test_translation_changes_psd(self):
        base = COUNTEREXAMPLE_VERTS
        shifted = [tuple(v[i] - base[0][i] for i in range(4)) for v in base]
        self.assertEqual(psd_failures(base), [3])
        self.assertEqual(psd_failures(shifted), [])  # origin becomes a vertex

    def test_dilating_counterexample_restores_psd(self):
        for m in (2, 3):
            vv = [tuple(m * x for x in v) for v in COUNTEREXAMPLE_VERTS]
            self.assertEqual(psd_failures(vv), [])


class TestBoxesAndFamilies(unittest.TestCase):
    def test_box_values(self):
        self.assertEqual(box_h_star((1, 1, 1), (1, 1, 1)),
                         [0, 24, 153, 114, 9, 0])
        self.assertEqual(box_h_star((1, 1, 1, 1), (1, 1, 1, 1)),
                         [0, 80, 952, 1592, 480, 16, 0])

    def test_box_nonnegative_samples(self):
        for sides in [(1, 2, 3), (2, 2, 2), (1, 1, 1, 1), (3, 1)]:
            d = len(sides)
            for form in itertools.product((-1, 0, 1, 2), repeat=d):
                if all(v == 0 for v in form):
                    continue
                self.assertTrue(all(v >= 0
                                    for v in box_h_star(sides, form)))

    def test_reeve_psd(self):
        for r in range(1, 31):
            self.assertEqual(psd_failures(reeve_simplex(4, (1, 1, 1, r))),
                             [])
            self.assertEqual(psd_failures(reeve_simplex(3, (1, 1, r))), [])


class TestCensus(unittest.TestCase):
    def test_census_3d_no_failures(self):
        res = census_random(3, 6, 600, seed=6)
        self.assertGreater(res["checked"], 500)
        self.assertEqual(res["fail_simplices"], 0)

    def test_census_4d_rare_failure(self):
        res = census_random(4, 6, 2000, seed=7)
        self.assertEqual(res["checked"], 1971)
        self.assertEqual(res["fail_simplices"], 1)
        self.assertEqual(res["by_k"], {3: 1})
        self.assertEqual(res["det_fail"], [6])

    def test_census_origin_vertex_4d(self):
        res = census_random(4, 6, 800, seed=8, origin_vertex=True)
        self.assertEqual(res["fail_simplices"], 0)


if __name__ == "__main__":
    unittest.main()
