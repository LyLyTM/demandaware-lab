"""Demand-aware network throughput: exact small-scale census lab.

Formalisation (the lab's own, inspired by arXiv:2612.39041 abstract only):
  * n nodes, demand matrix D (Fraction entries, zero diagonal).
  * A topology is a simple undirected graph G with maximum degree <= d
    (per-node port budget).  Each undirected edge gives a directed arc of
    capacity 1 in each direction.
  * Throughput theta(G, D) = largest theta >= 0 such that the scaled
    demands theta * D can be routed simultaneously (fractional
    multi-commodity flow, splittable, multi-hop).
  * Demand-aware optimum theta*(D, d) = max over topologies G, deg <= d.
  * Demand-oblivious: G fixed before D is known.
  * Fractional relaxation: capacities c_ij >= 0 with per-node in/out
    budgets sum_j c_ij <= d, sum_i c_ij <= d, chosen jointly with routing
    (a single LP -- the polynomial side of the discreteness gap).

All arithmetic is exact (fractions.Fraction).  The LP solver is a
two-phase simplex with Bland's rule written for this lab; tests check it
against brute-force vertex enumeration on small random LPs.
"""

from fractions import Fraction
from itertools import combinations, permutations
import random

F = Fraction


# --------------------------------------------------------------------------
# Exact LP solver:  maximise c.x  s.t.  A_eq x = b_eq, A_le x <= b_le, x >= 0
# Two-phase simplex, Bland's rule, Fraction arithmetic.
# Returns (optimal value, optimal x) or None if infeasible.
# Raises ValueError if unbounded.
# --------------------------------------------------------------------------

def solve_lp(c, a_eq, b_eq, a_le, b_le):
    n = len(c)
    rows = []          # each: (coeffs list length N, rhs, basis index)
    # Variables: x_0..x_{n-1}, then one slack per <= row, then artificials.
    n_slack = len(a_le)
    n_art = len(a_eq)
    N = n + n_slack + n_art

    def make_row(coeffs, rhs, extra_idx):
        row = [F(0)] * (N + 1)
        for j, v in enumerate(coeffs):
            row[j] = F(v)
        if extra_idx is not None:
            row[extra_idx] = F(1)
        row[N] = F(rhs)
        return row

    basis = []
    for i, (a, b) in enumerate(zip(a_eq, b_eq)):
        if b < 0:
            a = [-v for v in a]
            b = -b
        rows.append(make_row(a, b, n + n_slack + i))
        basis.append(n + n_slack + i)
    for i, (a, b) in enumerate(zip(a_le, b_le)):
        if b < 0:
            raise ValueError("<= row with negative rhs unsupported")
        rows.append(make_row(a, b, n + i))
        basis.append(n + i)

    m = len(rows)

    def pivot(rows, basis, obj):
        """Run simplex for maximise obj.x (obj length N).  Mutates rows/basis.
        Returns optimal objective value.  Assumes current basis feasible."""
        # reduced costs r_j = obj_j - sum_i obj_{basis_i} * rows[i][j]
        while True:
            r = list(obj)
            val = F(0)
            for i in range(m):
                cb = obj[basis[i]]
                if cb:
                    row = rows[i]
                    val += cb * row[N]
                    for j in range(N):
                        if row[j]:
                            r[j] -= cb * row[j]
            in_basis = set(basis)
            enter = None
            for j in range(N):            # Bland: smallest index
                if j not in in_basis and r[j] > 0:
                    enter = j
                    break
            if enter is None:
                return val
            leave = None
            best_ratio = None
            for i in range(m):
                a = rows[i][enter]
                if a > 0:
                    ratio = rows[i][N] / a
                    if (best_ratio is None or ratio < best_ratio
                            or (ratio == best_ratio and basis[i] < basis[leave])):
                        best_ratio = ratio
                        leave = i
            if leave is None:
                raise ValueError("LP unbounded")
            piv = rows[leave][enter]
            prow = rows[leave]
            if piv != 1:
                prow = [v / piv for v in prow]
                rows[leave] = prow
            for i in range(m):
                if i != leave and rows[i][enter]:
                    factor = rows[i][enter]
                    rows[i] = [v - factor * pv for v, pv in zip(rows[i], prow)]
            basis[leave] = enter

    if n_art:
        obj1 = [F(0)] * N
        for i in range(n_art):
            obj1[n + n_slack + i] = F(-1)
        val1 = pivot(rows, basis, obj1)
        if val1 < 0:
            return None                    # infeasible
        # Drive any remaining artificials out of the basis (value 0).
        for i in range(m):
            if basis[i] >= n + n_slack:
                for j in range(n + n_slack):
                    if rows[i][j] != 0 and j not in basis:
                        piv = rows[i][j]
                        prow = [v / piv for v in rows[i]]
                        rows[i] = prow
                        for k in range(m):
                            if k != i and rows[k][j]:
                                factor = rows[k][j]
                                rows[k] = [v - factor * pv
                                           for v, pv in zip(rows[k], prow)]
                        basis[i] = j
                        break
        # Zero out artificial columns so they never re-enter.
        for i in range(m):
            for j in range(n + n_slack, N):
                rows[i][j] = F(0)

    obj = [F(0)] * N
    for j in range(n):
        obj[j] = F(c[j])
    val = pivot(rows, basis, obj)
    x = [F(0)] * n
    for i in range(m):
        if basis[i] < n:
            x[basis[i]] = rows[i][N]
    return val, x


# --------------------------------------------------------------------------
# Topology census
# --------------------------------------------------------------------------

def all_edges(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def graphs_max_degree(n, d):
    """All simple graphs on n labelled nodes with max degree <= d,
    as frozensets of edges (i, j), i < j."""
    edges = all_edges(n)
    out = []
    for mask in range(1 << len(edges)):
        deg = [0] * n
        chosen = []
        ok = True
        for k, (i, j) in enumerate(edges):
            if mask >> k & 1:
                deg[i] += 1
                deg[j] += 1
                if deg[i] > d or deg[j] > d:
                    ok = False
                    break
                chosen.append((i, j))
        if ok:
            out.append(frozenset(chosen))
    return out


def degrees(n, graph):
    deg = [0] * n
    for i, j in graph:
        deg[i] += 1
        deg[j] += 1
    return deg


# --------------------------------------------------------------------------
# Throughput LP for a fixed topology
# --------------------------------------------------------------------------

def throughput(n, graph, demand, direct_only=False):
    """Exact theta(G, D).  demand: n x n nested lists of Fraction."""
    arcs = []
    for i, j in graph:
        arcs.append((i, j))
        arcs.append((j, i))
    commodities = [(s, t) for s in range(n) for t in range(n)
                   if s != t and demand[s][t] > 0]
    if not commodities:
        return F(0)
    # Connectivity prune: a demanded pair in different components -> 0.
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, j in graph:
        parent[find(i)] = find(j)
    if any(find(s) != find(t) for s, t in commodities):
        return F(0)
    if direct_only:
        # theta limited by each demanded pair's direct arc (capacity 1),
        # and 0 if some demanded pair has no edge.
        theta = None
        arc_set = set(arcs)
        for s, t in commodities:
            if (s, t) not in arc_set:
                return F(0)
            bound = F(1) / demand[s][t]
            theta = bound if theta is None else min(theta, bound)
        return theta

    # Variables: theta, then f[k][a] for each commodity k and arc a.
    na = len(arcs)
    nvar = 1 + len(commodities) * na

    def var(k, a):
        return 1 + k * na + a

    a_eq, b_eq = [], []
    for k, (s, t) in enumerate(commodities):
        for node in range(n):
            if node == t:
                continue            # redundant conservation row
            row = [F(0)] * nvar
            for a, (i, j) in enumerate(arcs):
                if i == node:
                    row[var(k, a)] += 1
                if j == node:
                    row[var(k, a)] -= 1
            if node == s:
                row[0] = -demand[s][t]
            a_eq.append(row)
            b_eq.append(F(0))
    a_le, b_le = [], []
    for a in range(na):
        row = [F(0)] * nvar
        for k in range(len(commodities)):
            row[var(k, a)] = F(1)
        a_le.append(row)
        b_le.append(F(1))
    c = [F(0)] * nvar
    c[0] = F(1)
    res = solve_lp(c, a_eq, b_eq, a_le, b_le)
    if res is None:
        return F(0)
    return res[0]


def theta_upper_bound(n, graph, demand):
    """theta * rowsum_i <= out-degree_i and theta * colsum_j <= in-degree_j
    (every unit of demand must leave its source / enter its sink)."""
    deg = degrees(n, graph)
    bound = None
    for i in range(n):
        rs = sum(demand[i])
        cs = sum(demand[j][i] for j in range(n))
        for total in (rs, cs):
            if total > 0:
                b = F(deg[i]) / total
                bound = b if bound is None else min(bound, b)
    return F(0) if bound is None else bound


def aware_optimum(n, d, demand, graphs=None, direct_only=False):
    """max_G theta(G, D) over max-degree-d topologies; returns
    (theta*, list of optimal graphs).  Graphs are visited in decreasing
    upper-bound order and pruned once the bound cannot beat the best."""
    if graphs is None:
        graphs = graphs_max_degree(n, d)
    if direct_only:
        scored = [(None, g) for g in graphs]
    else:
        scored = sorted(((theta_upper_bound(n, g, demand), g) for g in graphs),
                        key=lambda t: t[0], reverse=True)
    best = F(-1)
    best_graphs = []
    for bound, g in scored:
        if bound is not None and bound < best:
            continue
        th = throughput(n, g, demand, direct_only=direct_only)
        if th > best:
            best = th
            best_graphs = [g]
        elif th == best:
            best_graphs.append(g)
    return best, best_graphs


def fractional_relaxation(n, d, demand):
    """Capacities c_ij >= 0, in/out budget d per node, chosen jointly
    with routing: one LP.  Upper bound on the demand-aware optimum."""
    pairs = [(i, j) for i in range(n) for j in range(n) if i != j]
    commodities = [(s, t) for s in range(n) for t in range(n)
                   if s != t and demand[s][t] > 0]
    if not commodities:
        return F(0)
    npair = len(pairs)
    # Variables: theta, c[p], f[k][p]
    nvar = 1 + npair + len(commodities) * npair

    def cvar(p):
        return 1 + p

    def fvar(k, p):
        return 1 + npair + k * npair + p

    a_eq, b_eq = [], []
    for k, (s, t) in enumerate(commodities):
        for node in range(n):
            if node == t:
                continue
            row = [F(0)] * nvar
            for p, (i, j) in enumerate(pairs):
                if i == node:
                    row[fvar(k, p)] += 1
                if j == node:
                    row[fvar(k, p)] -= 1
            if node == s:
                row[0] = -demand[s][t]
            a_eq.append(row)
            b_eq.append(F(0))
    a_le, b_le = [], []
    for p in range(npair):                      # flow <= capacity
        row = [F(0)] * nvar
        for k in range(len(commodities)):
            row[fvar(k, p)] = F(1)
        row[cvar(p)] = F(-1)
        a_le.append(row)
        b_le.append(F(0))
    for node in range(n):                       # out budget, in budget
        row = [F(0)] * nvar
        for p, (i, j) in enumerate(pairs):
            if i == node:
                row[cvar(p)] = F(1)
        a_le.append(row)
        b_le.append(F(d))
        row = [F(0)] * nvar
        for p, (i, j) in enumerate(pairs):
            if j == node:
                row[cvar(p)] = F(1)
        a_le.append(row)
        b_le.append(F(d))
    c = [F(0)] * nvar
    c[0] = F(1)
    res = solve_lp(c, a_eq, b_eq, a_le, b_le)
    return F(0) if res is None else res[0]


# --------------------------------------------------------------------------
# Demand families
# --------------------------------------------------------------------------

def permutation_demand(n, perm):
    """D[i][perm[i]] = 1 (perm must have no fixed points to be a demand)."""
    D = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        if perm[i] != i:
            D[i][perm[i]] = F(1)
    return D


def convex_combo(n, perms_weights):
    """Sum w_k * P_k, weights Fraction summing to 1 -> doubly stochastic
    (diagonal may be nonzero if a perm has fixed points; callers avoid)."""
    D = [[F(0)] * n for _ in range(n)]
    for perm, w in perms_weights:
        for i in range(n):
            D[i][perm[i]] += w
    return D


def derangements(n):
    return [p for p in permutations(range(n))
            if all(p[i] != i for i in range(n))]


def random_ds_demand(n, rng, terms=3):
    """Random doubly stochastic demand: convex combo of `terms` random
    derangements with random rational weights (denominator <= 12)."""
    ders = derangements(n)
    chosen = [rng.choice(ders) for _ in range(terms)]
    raw = [rng.randint(1, 6) for _ in range(terms)]
    total = sum(raw)
    weights = [F(r, total) for r in raw]
    return convex_combo(n, list(zip(chosen, weights)))


def random_sparse_substochastic(n, rng, max_nz=3):
    """Random doubly substochastic demand with <= max_nz nonzeros per
    row/column: convex combo of partial permutation matrices scaled by
    a rational factor <= 1.  Entries are multiples of 1/12."""
    D = [[F(0)] * n for _ in range(n)]
    terms = rng.randint(1, max_nz)
    for _ in range(terms):
        perm = list(range(n))
        rng.shuffle(perm)
        keep = [i for i in range(n) if perm[i] != i and rng.random() < 0.8]
        w = F(rng.randint(1, 4), 12)
        for i in keep:
            D[i][perm[i]] += w
    # Row/col sums <= terms * 4/12 <= 1 when terms <= 3; assert in tests.
    return D


def row_sums(D):
    return [sum(row) for row in D]


def col_sums(D):
    n = len(D)
    return [sum(D[i][j] for i in range(n)) for j in range(n)]


# --------------------------------------------------------------------------
# Heuristic topology search (local search over edge swaps)
# --------------------------------------------------------------------------

def local_search_topology(n, d, demand, rng, restarts=8):
    """Greedy hill-climbing: start from a random max-degree-d graph,
    repeatedly apply the best single edge add/remove/swap that strictly
    improves theta.  Returns (theta, graph)."""
    edges = all_edges(n)

    def feasible(g):
        return all(x <= d for x in degrees(n, g))

    best_overall = (F(-1), None)
    for _ in range(restarts):
        order = edges[:]
        rng.shuffle(order)
        g = frozenset()
        for e in order:
            cand = g | {e}
            if feasible(cand) and rng.random() < 0.7:
                g = cand
        cur = throughput(n, g, demand)
        improved = True
        while improved:
            improved = False
            neighbours = []
            for e in edges:
                if e not in g:
                    cand = g | {e}
                    if feasible(cand):
                        neighbours.append(cand)
                else:
                    neighbours.append(g - {e})
                    for e2 in edges:
                        if e2 not in g:
                            cand = (g - {e}) | {e2}
                            if feasible(cand):
                                neighbours.append(cand)
            for cand in neighbours:
                th = throughput(n, cand, demand)
                if th > cur:
                    cur, g = th, cand
                    improved = True
                    break
        if cur > best_overall[0]:
            best_overall = (cur, g)
    return best_overall
