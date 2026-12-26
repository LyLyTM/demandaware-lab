"""Benchmark tables for demandaware-lab (exact Fraction arithmetic).

Run:  python3 -m benchmarks.bench
All instances are seeded; every number printed is exact or a decimal
rendering of an exact Fraction.
"""

import random
import time
from fractions import Fraction as F

from demandaware.core import (
    aware_optimum, convex_combo, derangements, fractional_relaxation,
    graphs_max_degree, local_search_topology, permutation_demand,
    random_ds_demand, random_sparse_substochastic, row_sums, col_sums,
    throughput,
)


def dec(x, places=4):
    return f"{float(x):.{places}f}"


def mean(xs):
    return sum(xs, F(0)) / len(xs)


def table1_topology_counts():
    print("== T1. Topology census size (max degree <= d) ==")
    for n in (4, 5, 6):
        counts = [len(graphs_max_degree(n, d)) for d in (1, 2, 3)]
        print(f"  n={n}: d=1 {counts[0]:6d}   d=2 {counts[1]:6d}   "
              f"d=3 {counts[2]:6d}   (all graphs {2 ** (n * (n - 1) // 2)})")


def ds_family_n4():
    """9 derangement demands + 9 two-term convex combos (weights 1/3, 2/3)."""
    ders = derangements(4)
    family = [("perm", permutation_demand(4, p)) for p in ders]
    rng = random.Random(101)
    for _ in range(9):
        a, b = rng.sample(ders, 2)
        family.append(("combo2", convex_combo(4, [(a, F(1, 3)), (b, F(2, 3))])))
    return family


def table2_3_aware_oblivious(family):
    print("== T2. n=4, d=2: demand-aware vs best oblivious (DS family) ==")
    graphs = graphs_max_degree(4, 2)
    # theta[g][k]
    theta = [[throughput(4, g, D) for _, D in family] for g in graphs]
    aware = [max(theta[gi][k] for gi in range(len(graphs)))
             for k in range(len(family))]
    for label in ("perm", "combo2"):
        idx = [k for k, (lab, _) in enumerate(family) if lab == label]
        vals = [aware[k] for k in idx]
        print(f"  {label:6s} aware theta*: mean {dec(mean(vals))}  "
              f"min {dec(min(vals))}  max {dec(max(vals))}  "
              f"(fractional relaxation = 2 exactly)")
    print("== T3. Oblivious topologies judged on the same family ==")
    avg = [mean(row) for row in theta]
    worst = [min(row) for row in theta]
    gi_avg = max(range(len(graphs)), key=lambda i: avg[i])
    gi_worst = max(range(len(graphs)), key=lambda i: worst[i])
    aware_mean = mean(aware)
    print(f"  aware mean theta*            {dec(aware_mean)}")
    print(f"  best oblivious by average    {dec(avg[gi_avg])} "
          f"(edges {sorted(graphs[gi_avg])})")
    print(f"  best oblivious by worst case {dec(worst[gi_worst])} "
          f"(edges {sorted(graphs[gi_worst])})")
    print(f"  price of obliviousness (avg) {dec(aware_mean / avg[gi_avg])}x")
    perm_idx = [k for k, (lab, _) in enumerate(family) if lab == "perm"]
    aware_worst_perm = min(aware[k] for k in perm_idx)
    obl_worst_perm = max(min(theta[gi][k] for k in perm_idx)
                         for gi in range(len(graphs)))
    print(f"  worst permutation demand: aware {dec(aware_worst_perm)} vs "
          f"best oblivious {dec(obl_worst_perm)}")
    return aware


def table4_permutation_types():
    print("== T4. n=5, d=2: permutation demands by cycle type ==")
    graphs = graphs_max_degree(5, 2)
    c5 = frozenset({(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)})
    for label, perm in [("5-cycle", (1, 2, 3, 4, 0)),
                        ("3+2", (1, 2, 0, 4, 3))]:
        D = permutation_demand(5, perm)
        best, opt = aware_optimum(5, 2, D, graphs)
        print(f"  {label:8s} aware theta* {best} = {dec(best)}  "
              f"#optimal topologies {len(opt)}  "
              f"oblivious C5 {dec(throughput(5, c5, D))}")
    ders = derangements(5)
    vals = [throughput(5, c5, permutation_demand(5, p)) for p in ders]
    print(f"  oblivious C5 over all {len(ders)} derangements: "
          f"mean {dec(mean(vals))}  min {dec(min(vals))}  max {dec(max(vals))}")


def table5_degree_scaling(family):
    print("== T5. Degree budget scaling, n=4 DS family (mean aware theta*) ==")
    for d in (1, 2, 3):
        graphs = graphs_max_degree(4, d)
        vals = [aware_optimum(4, d, D, graphs)[0] for _, D in family]
        print(f"  d={d}: mean {dec(mean(vals))}  min {dec(min(vals))}  "
              f"max {dec(max(vals))}  (fractional = {d})")


def table6_sparse_decision():
    print("== T6. Sparse substochastic (<=3 nz/row/col), decision theta* >= 1 ==")
    rng = random.Random(202)
    for n, d, trials in [(5, 1, 40), (6, 1, 30), (5, 2, 12)]:
        graphs = graphs_max_degree(n, d)
        yes = 0
        ratios = []
        for _ in range(trials):
            D = random_sparse_substochastic(n, rng)
            scale = max(max(row_sums(D)), max(col_sums(D)))
            if scale == 0:
                continue
            D = [[v / scale for v in row] for row in D]   # boundary: max sum 1
            best, _ = aware_optimum(n, d, D, graphs)
            yes += best >= 1
            ratios.append(best / F(d))          # vs fractional optimum d
        print(f"  n={n} d={d}: theta*>=1 in {yes}/{len(ratios)} instances; "
              f"theta*/fractional mean {dec(mean(ratios))} "
              f"min {dec(min(ratios))}")


def table7_direct_vs_multihop(family, n5_demands):
    print("== T7. Direct-only routing vs multi-hop (aware optimum) ==")
    graphs4 = graphs_max_degree(4, 2)
    multi = [aware_optimum(4, 2, D, graphs4)[0] for _, D in family]
    direct = [aware_optimum(4, 2, D, graphs4, direct_only=True)[0]
              for _, D in family]
    print(f"  n=4 DS family: multi-hop mean {dec(mean(multi))}  "
          f"direct-only mean {dec(mean(direct))}  "
          f"direct=0 in {sum(1 for v in direct if v == 0)}/{len(direct)}")
    graphs5 = graphs_max_degree(5, 2)
    for D in n5_demands:
        m, _ = aware_optimum(5, 2, D, graphs5)
        dr, _ = aware_optimum(5, 2, D, graphs5, direct_only=True)
        print(f"  n=5 DS instance: multi-hop {dec(m)}  direct-only {dec(dr)}")


def table8_local_search(n5_demands):
    print("== T8. Local-search heuristic vs exact census, n=5 d=2 DS ==")
    graphs = graphs_max_degree(5, 2)
    rng = random.Random(303)
    hits = 0
    gaps = []
    for D in n5_demands:
        best, _ = aware_optimum(5, 2, D, graphs)
        heur, _ = local_search_topology(5, 2, D, rng, restarts=4)
        hits += heur == best
        gaps.append(best - heur)
        print(f"  exact {dec(best)}  heuristic {dec(heur)}  gap {dec(best - heur)}")
    print(f"  hit optimum {hits}/{len(n5_demands)}, mean gap {dec(mean(gaps))}")


def table9_support_density():
    print("== T9. Support density: DS = convex combo of k derangements, n=4 d=2 ==")
    graphs = graphs_max_degree(4, 2)
    rng = random.Random(404)
    for k in (1, 2, 3, 6):
        vals = []
        for _ in range(4):
            D = random_ds_demand(4, rng, terms=k)
            vals.append(aware_optimum(4, 2, D, graphs)[0])
        print(f"  k={k}: mean theta* {dec(mean(vals))}  "
              f"min {dec(min(vals))}  max {dec(max(vals))}")


def table10_integrality_gap(aware_n4):
    print("== T10. Integrality gap: theta*/d (fractional relaxation = d) ==")
    ratios = [v / 2 for v in aware_n4]
    print(f"  n=4 d=2 DS family: mean {dec(mean(ratios))}  "
          f"min {dec(min(ratios))}  max {dec(max(ratios))}")
    graphs6 = graphs_max_degree(6, 2)
    D = permutation_demand(6, (1, 2, 3, 4, 5, 0))
    best, opt = aware_optimum(6, 2, D, graphs6)
    print(f"  n=6 d=2 6-cycle permutation: theta* {best} = {dec(best)}  "
          f"#optimal topologies {len(opt)} of {len(graphs6)}")
    D = permutation_demand(6, (1, 0, 3, 2, 5, 4))
    best, opt = aware_optimum(6, 2, D, graphs6)
    print(f"  n=6 d=2 three swaps:         theta* {best} = {dec(best)}  "
          f"#optimal topologies {len(opt)} of {len(graphs6)}")


def main():
    start = time.time()
    table1_topology_counts()
    family = ds_family_n4()
    aware_n4 = table2_3_aware_oblivious(family)
    table4_permutation_types()
    table5_degree_scaling(family)
    table6_sparse_decision()
    rng = random.Random(505)
    n5_demands = [random_ds_demand(5, rng) for _ in range(3)]
    table7_direct_vs_multihop(family, n5_demands)
    table8_local_search(n5_demands)
    table9_support_density()
    table10_integrality_gap(aware_n4)
    print(f"total {time.time() - start:.1f}s")


if __name__ == "__main__":
    main()
