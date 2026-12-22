#!/usr/bin/env python3
"""C-3: is the 1-bit robust capacity an artifact of one invariant?

Pre-registered in METHOD.md. Compares six global graph invariants under the
same deterministic k-means codebook and the same vertex-isolation perturbation
model as C-1/C-1b. Pure Python standard library, fully deterministic.

Usage:
    python3 c3_invariants.py --out results_c3.json
"""
import argparse
import itertools
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
C1 = os.path.normpath(os.path.join(HERE, "..", "C1_谱唯一码本"))
if C1 not in sys.path:
    sys.path.insert(0, C1)

from c1_codebook import (graphs, fingerprints, isolate, normalise,  # noqa: E402
                         laplacian, UNLABELLED)
from c1b_degenerate import kmeans  # noqa: E402

N = 6
KS = (2, 4, 8)
PRIMARY_K = 4
PRIMARY_THRESHOLD = 0.50


def jacobi_eigenvalues(a, iterations=200):
    """Eigenvalues of a real symmetric matrix by cyclic Jacobi rotations."""
    n = len(a)
    m = [row[:] for row in a]
    for _ in range(iterations):
        p = q = 0
        biggest = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                v = abs(m[i][j])
                if v > biggest:
                    biggest, p, q = v, i, j
        if biggest < 1e-12:
            break
        apq = m[p][q]
        theta = (m[q][q] - m[p][p]) / (2.0 * apq)
        if theta >= 0:
            t = 1.0 / (theta + math.sqrt(1.0 + theta * theta))
        else:
            t = -1.0 / (-theta + math.sqrt(1.0 + theta * theta))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        app, aqq = m[p][p], m[q][q]
        m[p][p] = app - t * apq
        m[q][q] = aqq + t * apq
        m[p][q] = m[q][p] = 0.0
        for k in range(n):
            if k == p or k == q:
                continue
            akp, akq = m[k][p], m[k][q]
            m[k][p] = m[p][k] = c * akp - s * akq
            m[k][q] = m[q][k] = s * akp + c * akq
    return sorted(m[i][i] for i in range(n))


def all_pairs_distances(adj):
    """BFS distances; disconnected pairs are penalised with distance n."""
    n = len(adj)
    out = []
    for src in range(n):
        dist = [-1] * n
        dist[src] = 0
        queue = [src]
        for v in queue:
            for w in range(n):
                if adj[v][w] and dist[w] < 0:
                    dist[w] = dist[v] + 1
                    queue.append(w)
        out.append([d if d >= 0 else n for d in dist])
    return out


def h0_barcode_summary(adj):
    """Proxy: add edges by decreasing degree-sum, track component lifetimes."""
    n = len(adj)
    deg = [sum(row) for row in adj]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i][j]]
    edges.sort(key=lambda e: (-(deg[e[0]] + deg[e[1]]), e[0], e[1]))
    parent = list(range(n))
    size = [1] * n
    birth = {v: 0 for v in range(n)}
    lifetimes = []

    def find(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    for step, (u, v) in enumerate(edges, start=1):
        ru, rv = find(u), find(v)
        if ru == rv:
            continue
        if size[ru] < size[rv]:
            ru, rv = rv, ru
        parent[rv] = ru
        size[ru] += size[rv]
        lifetimes.append(step - birth[rv])
    final_components = len({find(v) for v in range(n)})
    total_life = sum(lifetimes)
    max_life = max(lifetimes) if lifetimes else 0
    return (total_life, max_life, final_components)


def invariants(adj):
    """Return {name: raw numeric vector}; all later normalisation is shared."""
    coeffs, deg, moments = fingerprints(adj)
    eig = jacobi_eigenvalues(laplacian(adj))
    dist = all_pairs_distances(adj)
    pairs = [(dist[i][j], i, j) for i in range(N) for j in range(i + 1, N)]
    wiener = sum(d for d, _, _ in pairs)
    efficiency = sum(1.0 / d for d, _, _ in pairs)
    return {
        "MOM": list(moments),
        "DEG": list(deg),
        "LAM2": [eig[1], eig[1] - eig[0], eig[-1] - eig[0]],
        "WIEN": [wiener, efficiency, max(d for d, _, _ in pairs)],
        "H0": list(h0_barcode_summary(adj)),
        "COMB": list(moments) + list(deg) + [eig[1], efficiency],
    }


def preservation(reps, vectors, k, invariant_fn, r):
    centroids, labels = kmeans(vectors, k)
    kept = total = 0
    for adj, label in zip(reps, labels):
        for subset in itertools.combinations(range(N), r):
            q = normalise(invariant_fn(isolate(adj, subset)))
            got = min(range(k), key=lambda c: distance(q, centroids[c]))
            total += 1
            kept += int(got == label)
    return round(kept / total, 4), centroids, labels


def distance(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results_c3.json")
    ap.add_argument("--codebook", default="codebook.json")
    args = ap.parse_args()

    t0 = time.time()
    reps, seen = [], set()
    for adj in graphs(N):
        a, d, _ = fingerprints(adj)
        key = (a, d)
        if key not in seen:
            seen.add(key)
            reps.append(adj)
    assert len(reps) == UNLABELLED[N], "codebook must contain all 156 classes"
    print("classes:", len(reps))

    raw = {name: [invariants(adj)[name] for adj in reps]
           for name in ("MOM", "DEG", "LAM2", "WIEN", "H0", "COMB")}
    vectors = {name: [normalise(v) for v in seq] for name, seq in raw.items()}

    report = {
        "n": N,
        "classes": len(reps),
        "preregistered_threshold": PRIMARY_THRESHOLD,
        "primary_K": PRIMARY_K,
        "tests": [],
        "verdict": {},
    }
    codebook = {"n": N, "classes": len(reps), "entry": {}}

    for name in vectors:
        fn = lambda adj, nm=name: invariants(adj)[nm]  # noqa: E731
        for k in KS:
            one, _, _ = preservation(reps, vectors[name], k, fn, 1)
            two, centroids, labels = preservation(reps, vectors[name], k, fn, 2)
            row = {
                "invariant": name,
                "K": k,
                "bits": round(math.log2(k), 3),
                "one_vertex_preservation": one,
                "two_vertex_preservation": two,
                "chance_baseline": round(1.0 / k, 4),
            }
            report["tests"].append(row)
            print("%-5s K=%-2d 1v=%.4f  2v=%.4f  chance=%.4f" %
                  (name, k, one, two, 1.0 / k))
            codebook["entry"]["%s_K%d" % (name, k)] = {
                "invariant": name,
                "K": k,
                "dim": len(centroids[0]),
                "centroids": [[round(x, 8) for x in c] for c in centroids],
                "labels": labels,
                "classes": len(reps),
            }

    # METHOD.md §9 clarification: apparatus validity is judged by the C-1b
    # baseline invariant MOM@K=2. A candidate failing its own K=2 check is
    # eliminated from the screen, not an apparatus failure.
    by_key = {(r["invariant"], r["K"]): r for r in report["tests"]}
    apparatus_valid = (by_key[("MOM", 2)]["two_vertex_preservation"]
                       >= PRIMARY_THRESHOLD)
    eligible = [r for r in report["tests"]
                if r["K"] == 2 and r["two_vertex_preservation"] >= PRIMARY_THRESHOLD]
    eligible_names = {r["invariant"] for r in eligible}
    qualified_primary = [r for r in report["tests"]
                         if r["K"] == PRIMARY_K and r["invariant"] in eligible_names]
    best = max(qualified_primary, key=lambda r: r["two_vertex_preservation"])
    breakthrough = best["two_vertex_preservation"] >= PRIMARY_THRESHOLD

    report["eligible_candidates"] = sorted(eligible_names)
    report["eliminated_candidates"] = sorted(
        {r["invariant"] for r in report["tests"] if r["K"] == 2} - eligible_names)
    report["best_primary"] = best
    report["verdict"] = {
        "H_C3a_breakthrough": apparatus_valid and breakthrough,
        "H_C3b_one_bit_ceiling": apparatus_valid and not breakthrough,
        "apparatus_valid": apparatus_valid,
        "claim": (
            "至少一个合格不变量把 2 比特保持率推到阈值以上"
            if (apparatus_valid and breakthrough)
            else ("1 比特为本图族/扰动模型下的实际上限" if apparatus_valid
                  else "实验装置失效：C-1b 基线 MOM@K=2 复现未达阈值，不解读主假设")
        ),
        "scope": "n=6, 156 unlabelled graphs, isolate-vertex perturbation only",
        "seconds": round(time.time() - t0, 2),
    }
    codebook["verdict"] = report["verdict"]
    codebook["generated_by"] = "c3_invariants.py (C-3, preregistered)"

    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    with open(args.codebook, "w", encoding="utf-8") as f:
        json.dump(codebook, f, ensure_ascii=False, indent=2)
    print("\nVERDICT:", report["verdict"]["claim"])
    print("WROTE", args.out, "and", args.codebook,
          "(%.1fs)" % (time.time() - t0))


if __name__ == "__main__":
    main()
