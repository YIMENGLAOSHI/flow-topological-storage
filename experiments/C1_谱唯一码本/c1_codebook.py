#!/usr/bin/env python3
"""C-1: zero-hardware test of spectral codebook uniqueness and robustness.

Question (C-001): can a graph's Laplacian spectrum (+ a second fingerprint)
uniquely label a symbol, and does local vertex loss preserve the label?

Pure standard library. No numpy / networkx required.

Method
  1. Enumerate ALL simple labelled graphs on n = 1..N vertices (2^(n(n-1)/2)).
  2. Fingerprint A = exact Laplacian characteristic polynomial coefficients
     (computed with Newton identities, integer arithmetic only).
  3. Fingerprint B = Fingerprint A + sorted degree sequence.
  4. Compare the number of distinct fingerprints with the known number of
     UNLABELLED graphs (OEIS A000088). If equal, the fingerprint separates
     every non-isomorphic graph at that n.
  5. Robustness: isolate one vertex (model: atom removed, empty slot remains)
     and measure exact-match rate and nearest-neighbour top-1 accuracy.

Usage:
    python3 c1_codebook.py                 # n <= 6
    python3 c1_codebook.py --n-max 7       # slow, 2^21 graphs
    python3 c1_codebook.py --out results.json
"""
import argparse
import itertools
import json
import math
import os
import sys
import time

# OEIS A000088: number of unlabelled simple graphs with n nodes, n = 1..7
UNLABELLED = {1: 1, 2: 2, 3: 4, 4: 11, 5: 34, 6: 156, 7: 1044}


def graphs(n):
    edges = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        adj = [[0] * n for _ in range(n)]
        for k, (i, j) in enumerate(edges):
            if mask >> k & 1:
                adj[i][j] = adj[j][i] = 1
        yield adj


def matmul(a, b):
    n = len(a)
    return [[sum(a[i][t] * b[t][j] for t in range(n)) for j in range(n)]
            for i in range(n)]


def laplacian(adj):
    n = len(adj)
    return [[(sum(adj[i]) if i == j else -adj[i][j]) for j in range(n)]
            for i in range(n)]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def charpoly_and_moments(L, kmax=4):
    """Return (coefficients c1..cn, moments p1..pkmax) as exact integers."""
    n = len(L)
    ident = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    power = ident
    c = [1]
    moments = []
    for k in range(1, n + 1):
        power = matmul(power, L)
        p_k = trace(power)
        moments.append(p_k)
        total = sum(c[k - i] * moments[i - 1] for i in range(1, k + 1))
        if total % k:
            raise ArithmeticError("Newton identity did not divide exactly")
        c.append(-total // k)
    return tuple(c[1:]), tuple(moments[:kmax])


def fingerprints(adj):
    L = laplacian(adj)
    coeffs, moments = charpoly_and_moments(L)
    deg = tuple(sorted(sum(row) for row in adj))
    return coeffs, deg, moments


def normalise(vec):
    v = [float(x) for x in vec]
    norm = math.sqrt(sum(x * x for x in v))
    return tuple(x / norm for x in v) if norm else tuple(v)


def distance(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def isolate(adj, vertices):
    out = [row[:] for row in adj]
    for v in vertices:
        for j in range(len(adj)):
            out[v][j] = out[j][v] = 0
    return out


def run(n_max=6, out_path=None):
    report = {"n_max": n_max, "per_n": {}, "robustness": {}, "verdict": {}}
    all_codebooks = {}

    for n in range(1, n_max + 1):
        t0 = time.time()
        fp_a, fp_b = set(), set()
        moment_by_b = {}
        total = 0
        for adj in graphs(n):
            total += 1
            a, d, m = fingerprints(adj)
            fp_a.add(a)
            fp_b.add((a, d))
            moment_by_b.setdefault((a, d), normalise(m))
        unlabelled = UNLABELLED.get(n)
        report["per_n"][str(n)] = {
            "labelled_graphs": total,
            "distinct_charpoly": len(fp_a),
            "distinct_charpoly_plus_degree": len(fp_b),
            "unlabelled_graphs_reference": unlabelled,
            "charpoly_cannot_separate": unlabelled is not None and len(fp_a) < unlabelled,
            "combined_fingerprint_complete": unlabelled is not None and len(fp_b) == unlabelled,
            "codebook_bits": round(math.log2(len(fp_b)), 3) if len(fp_b) > 1 else 0,
            "seconds": round(time.time() - t0, 2),
        }
        # canonical representative per class: first encountered adjacency
        reps, seen = [], set()
        for adj in graphs(n):
            a, d, m = fingerprints(adj)
            key = (a, d)
            if key not in seen:
                seen.add(key)
                reps.append((adj, key, normalise(m)))
        all_codebooks[n] = reps
        print("n=%d  graphs=%d  charpoly=%d  combined=%d  unlabelled=%s  bits=%.3f  %.1fs" %
              (n, total, len(fp_a), len(fp_b), unlabelled,
               math.log2(len(fp_b)) if len(fp_b) > 1 else 0, time.time() - t0))

    # Robustness on the largest n actually computed
    n = n_max
    reps = all_codebooks[n]
    book = [(key, vec) for _, key, vec in reps]
    for frac, k_removed in (("one_vertex", 1), ("30_percent", max(1, round(n * 0.3)))):
        exact = 0
        top1 = 0
        trials = 0
        for adj, key, _ in reps:
            for subset in itertools.combinations(range(n), k_removed):
                perturbed = isolate(adj, subset)
                a, d, m = fingerprints(perturbed)
                pk = (a, d)
                trials += 1
                if pk == key:
                    exact += 1
                q = normalise(m)
                best = min(book, key=lambda item: distance(q, item[1]))
                if best[0] == key:
                    top1 += 1
        report["robustness"][frac] = {
            "n": n, "vertices_removed": k_removed, "trials": trials,
            "exact_match_rate": round(exact / trials, 4) if trials else None,
            "nearest_neighbour_top1_accuracy": round(top1 / trials, 4) if trials else None,
        }
        print("%s: exact=%.4f  top1=%.4f  trials=%d" %
              (frac, exact / trials, top1 / trials, trials))

    biggest = report["per_n"][str(n)]
    collisions = [k for k, v in report["per_n"].items()
                  if v["charpoly_cannot_separate"]]
    report["verdict"] = {
        "H_C3_collision_detected": bool(collisions),
        "H_C3_collision_sizes": [int(k) for k in collisions],
        "H_C3_combined_complete_at_nmax": biggest["combined_fingerprint_complete"],
        "H_C2_exact_match_threshold": 0.50,
        "H_C2_passes": report["robustness"]["30_percent"]["exact_match_rate"] >= 0.50,
        "note": "H-C2 threshold from pre-registration: >=50% exact match after 30% vertex loss",
    }

    if out_path:
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(report, f, ensure_ascii=False, indent=2)
        print("WROTE", out_path)
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-max", type=int, default=6)
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.n_max > 6:
        print("WARNING: n>6 enumerates 2^(n(n-1)/2) graphs and is slow", file=sys.stderr)
    run(args.n_max, args.out)


if __name__ == "__main__":
    main()
