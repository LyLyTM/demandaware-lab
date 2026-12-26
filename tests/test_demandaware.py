import random
import unittest
from fractions import Fraction as F
from itertools import combinations

from demandaware.core import (
    aware_optimum, convex_combo, degrees, derangements,
    fractional_relaxation, graphs_max_degree, local_search_topology,
    permutation_demand, random_ds_demand, random_sparse_substochastic,
    row_sums, col_sums, solve_lp, throughput, theta_upper_bound,
)


def vertex_enumeration_lp(c, a_eq, b_eq, a_le, b_le):
    """Brute-force optimum of max c.x, A_eq x = b_eq, A_le x <= b_le, x >= 0
    by enumerating basic solutions.  Small instances only."""
    n = len(c)
    # Convert to equality form with slacks.
    rows = [list(map(F, a)) + [F(0)] * len(a_le) for a in a_eq]
    rhs = list(map(F, b_eq))
    for i, a in enumerate(a_le):
        row = list(map(F, a)) + [F(0)] * len(a_le)
        row[n + i] = F(1)
        rows.append(row)
        rhs.append(F(b_le[i]))
    N = n + len(a_le)
    # Drop redundant equality rows (rank reduction on [rows | rhs]).
    mat = [rows[i] + [rhs[i]] for i in range(len(rows))]
    rank_rows = []
    r = 0
    for col in range(N):
        piv = next((i for i in range(r, len(mat)) if mat[i][col] != 0), None)
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        pv = mat[r][col]
        mat[r] = [v / pv for v in mat[r]]
        for i in range(len(mat)):
            if i != r and mat[i][col] != 0:
                factor = mat[i][col]
                mat[i] = [v - factor * w for v, w in zip(mat[i], mat[r])]
        rank_rows.append(mat[r])
        r += 1
    for i in range(r, len(mat)):
        if all(mat[i][j] == 0 for j in range(N)) and mat[i][N] != 0:
            return None                     # inconsistent
    rows = [row[:N] for row in rank_rows]
    rhs = [row[N] for row in rank_rows]
    m = len(rows)
    best = None
    for basis in combinations(range(N), m):
        # Solve rows[:, basis] x_B = rhs by Gauss elimination.
        mat = [[rows[i][j] for j in basis] + [rhs[i]] for i in range(m)]
        ok = True
        for col in range(m):
            piv = next((r for r in range(col, m) if mat[r][col] != 0), None)
            if piv is None:
                ok = False
                break
            mat[col], mat[piv] = mat[piv], mat[col]
            pv = mat[col][col]
            mat[col] = [v / pv for v in mat[col]]
            for r in range(m):
                if r != col and mat[r][col] != 0:
                    factor = mat[r][col]
                    mat[r] = [v - factor * w for v, w in zip(mat[r], mat[col])]
        if not ok:
            continue
        x = [F(0)] * N
        for i, j in enumerate(basis):
            x[j] = mat[i][m]
        if any(v < 0 for v in x):
            continue
        val = sum(F(c[j]) * x[j] for j in range(n))
        if best is None or val > best:
            best = val
    return best


class TestExactLP(unittest.TestCase):
    def test_against_vertex_enumeration(self):
        rng = random.Random(42)
        for _ in range(30):
            n = rng.randint(2, 4)
            m_eq = rng.randint(0, 2)
            m_le = rng.randint(1, 3)
            c = [F(rng.randint(-2, 3)) for _ in range(n)]
            a_eq = [[F(rng.randint(-2, 2)) for _ in range(n)]
                    for _ in range(m_eq)]
            x0 = [F(rng.randint(0, 2)) for _ in range(n)]   # feasible point
            b_eq = [sum(a[j] * x0[j] for j in range(n)) for a in a_eq]
            a_le = [[F(rng.randint(0, 2)) for _ in range(n)]
                    for _ in range(m_le)]
            b_le = [sum(a[j] * x0[j] for j in range(n)) + rng.randint(0, 2)
                    for a in a_le]
            # Box constraints keep the LP bounded.
            for j in range(n):
                row = [F(0)] * n
                row[j] = F(1)
                a_le.append(row)
                b_le.append(F(3))
            got = solve_lp(c, a_eq, b_eq, a_le, b_le)
            want = vertex_enumeration_lp(c, a_eq, b_eq, a_le, b_le)
            self.assertIsNotNone(got)
            self.assertEqual(got[0], want)
            # Returned x is feasible and attains the value.
            x = got[1]
            self.assertTrue(all(v >= 0 for v in x))
            for a, b in zip(a_eq, b_eq):
                self.assertEqual(sum(a[j] * x[j] for j in range(n)), b)
            for a, b in zip(a_le, b_le):
                self.assertLessEqual(sum(a[j] * x[j] for j in range(n)), b)
            self.assertEqual(sum(c[j] * x[j] for j in range(n)), got[0])

    def test_infeasible(self):
        self.assertIsNone(solve_lp([F(1)], [[F(1)]], [F(-1)], [], []))


class TestThroughputKnownCases(unittest.TestCase):
    def test_two_nodes(self):
        D = [[F(0), F(1)], [F(1), F(0)]]
        self.assertEqual(throughput(2, frozenset({(0, 1)}), D), F(1))
        self.assertEqual(throughput(2, frozenset(), D), F(0))

    def test_triangle_rotation_multihop_beats_direct(self):
        tri = frozenset({(0, 1), (1, 2), (0, 2)})
        D = permutation_demand(3, (1, 2, 0))
        self.assertEqual(throughput(3, tri, D), F(3, 2))
        self.assertEqual(throughput(3, tri, D, direct_only=True), F(1))

    def test_triangle_uniform(self):
        tri = frozenset({(0, 1), (1, 2), (0, 2)})
        D = [[F(0) if i == j else F(1, 2) for j in range(3)]
             for i in range(3)]
        self.assertEqual(throughput(3, tri, D), F(2))

    def test_scaling(self):
        rng = random.Random(7)
        D = random_ds_demand(4, rng)
        g = frozenset({(0, 1), (1, 2), (2, 3), (3, 0)})
        th = throughput(4, g, D)
        D2 = [[v * 2 for v in row] for row in D]
        self.assertEqual(throughput(4, g, D2), th / 2)

    def test_adding_edge_never_hurts(self):
        rng = random.Random(11)
        for _ in range(10):
            D = random_ds_demand(4, rng)
            g = frozenset({(0, 1), (1, 2), (2, 3)})
            base = throughput(4, g, D)
            for e in [(0, 2), (0, 3), (1, 3)]:
                self.assertGreaterEqual(throughput(4, g | {e}, D), base)

    def test_upper_bound_valid(self):
        rng = random.Random(13)
        for _ in range(10):
            D = random_ds_demand(4, rng)
            for g in graphs_max_degree(4, 2)[::7]:
                self.assertLessEqual(throughput(4, g, D),
                                     theta_upper_bound(4, g, D))


class TestAwareVsRelaxations(unittest.TestCase):
    def test_fractional_closed_form(self):
        # theta_frac = d / max(max rowsum, max colsum): direct routing
        # c = theta*D attains it; source/sink budgets forbid more.
        rng = random.Random(17)
        for _ in range(8):
            D = random_sparse_substochastic(4, rng)
            scale = max(max(row_sums(D)), max(col_sums(D)))
            if scale == 0:
                continue
            for d in (1, 2):
                self.assertEqual(fractional_relaxation(4, d, D),
                                 F(d) / scale)

    def test_fractional_ds_equals_d(self):
        rng = random.Random(19)
        for _ in range(5):
            D = random_ds_demand(4, rng)
            self.assertEqual(fractional_relaxation(4, 2, D), F(2))

    def test_aware_at_most_fractional_at_least_oblivious(self):
        rng = random.Random(23)
        graphs = graphs_max_degree(4, 2)
        for _ in range(6):
            D = random_ds_demand(4, rng)
            best, _ = aware_optimum(4, 2, D, graphs)
            self.assertLessEqual(best, F(2))
            for g in graphs[::9]:
                self.assertGreaterEqual(best, throughput(4, g, D))

    def test_permutation_demand_theta_at_least_one_d2(self):
        # Support of a permutation demand has max degree 2; direct
        # routing on the support graph gives theta = 1.
        for perm in derangements(4):
            D = permutation_demand(4, perm)
            best, _ = aware_optimum(4, 2, D)
            self.assertGreaterEqual(best, F(1))

    def test_direct_only_at_most_multihop(self):
        rng = random.Random(29)
        for _ in range(6):
            D = random_ds_demand(4, rng)
            multi, _ = aware_optimum(4, 2, D)
            direct, _ = aware_optimum(4, 2, D, direct_only=True)
            self.assertLessEqual(direct, multi)

    def test_degree_monotone(self):
        rng = random.Random(31)
        D = random_ds_demand(4, rng)
        vals = [aware_optimum(4, d, D)[0] for d in (1, 2, 3)]
        self.assertLessEqual(vals[0], vals[1])
        self.assertLessEqual(vals[1], vals[2])


class TestDemandFamilies(unittest.TestCase):
    def test_ds_row_col_sums(self):
        rng = random.Random(37)
        for n in (4, 5):
            for _ in range(10):
                D = random_ds_demand(n, rng)
                self.assertEqual(row_sums(D), [F(1)] * n)
                self.assertEqual(col_sums(D), [F(1)] * n)
                self.assertTrue(all(D[i][i] == 0 for i in range(n)))

    def test_sparse_substochastic(self):
        rng = random.Random(41)
        for _ in range(30):
            D = random_sparse_substochastic(5, rng, max_nz=3)
            self.assertTrue(all(s <= 1 for s in row_sums(D)))
            self.assertTrue(all(s <= 1 for s in col_sums(D)))
            for i in range(5):
                self.assertLessEqual(sum(1 for v in D[i] if v > 0), 3)
                self.assertLessEqual(
                    sum(1 for j in range(5) if D[j][i] > 0), 3)
                self.assertEqual(D[i][i], F(0))

    def test_convex_combo_ds(self):
        ders = derangements(4)
        D = convex_combo(4, [(ders[0], F(1, 3)), (ders[1], F(2, 3))])
        self.assertEqual(row_sums(D), [F(1)] * 4)
        self.assertEqual(col_sums(D), [F(1)] * 4)


class TestCensusAndHeuristic(unittest.TestCase):
    def test_graph_counts(self):
        self.assertEqual(len(graphs_max_degree(4, 2)), 41)
        self.assertEqual(len(graphs_max_degree(4, 3)), 64)
        self.assertEqual(len(graphs_max_degree(5, 2)), 253)
        for g in graphs_max_degree(5, 2):
            self.assertTrue(all(x <= 2 for x in degrees(5, g)))

    def test_local_search_never_beats_optimum(self):
        rng = random.Random(43)
        D = random_ds_demand(4, rng)
        best, _ = aware_optimum(4, 2, D)
        heur, g = local_search_topology(4, 2, D, rng, restarts=4)
        self.assertLessEqual(heur, best)
        self.assertTrue(all(x <= 2 for x in degrees(4, g)))
        self.assertEqual(heur, throughput(4, g, D))


if __name__ == "__main__":
    unittest.main()
