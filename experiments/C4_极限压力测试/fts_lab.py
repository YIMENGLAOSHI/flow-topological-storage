#!/usr/bin/env python3
"""Shared, dependency-free lab utilities for C-4/C-5/C-6.

Reuses the audited implementations from C-1/C-1b/C-3 rather than rewriting
fingerprints. Adds: graph-family generators, weighted invariants, perturbation
operators, Wilson intervals and Bonferroni-corrected binomial tests.

Every generator is seeded; every result is deterministic and machine-checkable.
"""
import itertools
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
C1 = os.path.normpath(os.path.join(HERE, "..", "C1_谱唯一码本"))
C3 = os.path.normpath(os.path.join(HERE, "..", "C3_不变量筛选"))
for p in (C1, C3):
    if p not in sys.path:
        sys.path.insert(0, p)

from c1_codebook import (graphs, fingerprints, laplacian, normalise,  # noqa: E402
                         distance, isolate, UNLABELLED)
from c1b_degenerate import kmeans  # noqa: E402
from c3_invariants import (jacobi_eigenvalues, all_pairs_distances,  # noqa: E402
                           h0_barcode_summary)

SEED = 20261222


# ---------------------------------------------------------------- graph sets

def reps_n6():
    """All 156 unlabelled n=6 representatives (signature dedup, proven at n<=6)."""
    reps, seen = [], set()
    for adj in graphs(6):
        coeffs, deg, _ = fingerprints(adj)
        key = (coeffs, deg)
        if key not in seen:
            seen.add(key)
            reps.append(adj)
    assert len(reps) == UNLABELLED[6]
    return reps


def reps_n7_signature():
    """Extend every n=6 representative by a 7th vertex in all 2^6 ways.

    Deduplicated by (charpoly, degree sequence). C-1 proved this signature
    separates all isomorphism classes at n<=6 ONLY; at n=7 collisions are
    possible, so the result is labelled SIGNATURE_CLASSES, not unlabelled graphs.
    """
    reps, seen = [], set()
    for base in reps_n6():
        n = 6
        for mask in range(1 << n):
            adj = [row[:] + [0] for row in base] + [[0] * (n + 1)]
            for j in range(n):
                if mask >> j & 1:
                    adj[n][j] = adj[j][n] = 1
            coeffs, deg, _ = fingerprints(adj)
            key = (coeffs, deg)
            if key not in seen:
                seen.add(key)
                reps.append(adj)
    return reps


def sample_graphs(n, count, seed, p=0.5):
    """Deterministic G(n,p) sample; explicitly SAMPLED, not exhaustive."""
    rng = random.Random(seed)
    edges = list(itertools.combinations(range(n), 2))
    out, seen = [], set()
    while len(out) < count:
        adj = [[0] * n for _ in range(n)]
        for i, j in edges:
            if rng.random() < p:
                adj[i][j] = adj[j][i] = 1
        key = tuple(tuple(row) for row in adj)
        if key not in seen:
            seen.add(key)
            out.append(adj)
    return out


def geometric_graphs(n, count, seed, radius):
    """Unit-disk graphs: edges iff planar distance <= radius.

    Coarse model of Rydberg blockade-radius graphs; no quantum dynamics.
    """
    rng = random.Random(seed)
    out, seen = [], set()
    while len(out) < count:
        pts = [(rng.random(), rng.random()) for _ in range(n)]
        adj = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if math.dist(pts[i], pts[j]) <= radius:
                    adj[i][j] = adj[j][i] = 1
        key = tuple(tuple(row) for row in adj)
        if key not in seen:
            seen.add(key)
            out.append(adj)
    return out


# ---------------------------------------------------------------- invariants

def invariants(adj):
    """The six C-3 invariants, unchanged."""
    n = len(adj)
    L = laplacian(adj)
    moms = []
    power = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    for _ in range(4):
        power = [[sum(power[i][t] * L[t][j] for t in range(n)) for j in range(n)]
                 for i in range(n)]
        moms.append(sum(power[i][i] for i in range(n)))
    deg = tuple(sorted(sum(row) for row in adj))
    lam2 = jacobi_eigenvalues(L)[1]
    dists = all_pairs_distances(adj)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    wien = sum(dists[i][j] for i, j in pairs) / len(pairs) if pairs else 0.0
    eff = sum(1.0 / dists[i][j] for i, j in pairs) / len(pairs) if pairs else 0.0
    h0 = h0_barcode_summary(adj)
    mom = normalise(moms)
    degv = normalise(deg)
    lamv = normalise((lam2,))
    comb = normalise(tuple(moms) + tuple(deg) + (lam2,))
    return {
        "MOM": mom,
        "DEG": degv,
        "LAM2": lamv,
        "WIEN": normalise((wien, eff)),
        "H0": normalise(h0),
        "COMB": comb,
    }


def weighted_invariants(adj, weight_of_edge):
    """Weighted analogues: weight matrices turn topology into channel+weights."""
    n = len(adj)
    W = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i][j]:
                w = weight_of_edge(i, j)
                W[i][j] = W[j][i] = w
    L = [[(sum(W[i]) if i == j else -W[i][j]) for j in range(n)] for i in range(n)]
    moms = []
    power = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(4):
        power = [[sum(power[i][t] * L[t][j] for t in range(n)) for j in range(n)]
                 for i in range(n)]
        moms.append(sum(power[i][i] for i in range(n)))
    lam2 = jacobi_eigenvalues(L)[1]
    # weighted shortest path: cost = 1/w
    d = [[math.inf] * n for _ in range(n)]
    for i in range(n):
        d[i][i] = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if W[i][j] > 0:
                d[i][j] = d[j][i] = 1.0 / W[i][j]
    for k in range(n):
        for i in range(n):
            for j in range(n):
                if d[i][k] + d[k][j] < d[i][j]:
                    d[i][j] = d[i][k] + d[k][j]
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)
             if math.isfinite(d[i][j])]
    eff = sum(1.0 / d[i][j] for i, j in pairs) / len(pairs) if pairs else 0.0
    return {
        "WLAM2": normalise((lam2,)),
        "WMOM": normalise(moms),
        "WEFF": normalise((eff,)),
    }


# ---------------------------------------------------------------- perturbation

def delete_edges(adj, k, seed):
    rng = random.Random(seed)
    edges = [(i, j) for i in range(len(adj)) for j in range(i + 1, len(adj))
             if adj[i][j]]
    rng.shuffle(edges)
    out = [row[:] for row in adj]
    for i, j in edges[:k]:
        out[i][j] = out[j][i] = 0
    return out


def add_edges(adj, k, seed):
    rng = random.Random(seed)
    edges = [(i, j) for i in range(len(adj)) for j in range(i + 1, len(adj))
             if not adj[i][j]]
    rng.shuffle(edges)
    out = [row[:] for row in adj]
    for i, j in edges[:k]:
        out[i][j] = out[j][i] = 1
    return out


def gaussian_noise(vec, sigma, seed):
    rng = random.Random(seed)
    return tuple(x + rng.gauss(0.0, sigma) for x in vec)


# ---------------------------------------------------------------- statistics

def wilson(k, n, z=1.96):
    """Wilson 95% interval for a binomial proportion."""
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    den = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (round(max(0.0, centre - half), 4), round(min(1.0, centre + half), 4))


def binom_test(p_hat, p0, n):
    """Two-sided z-test against a fixed null; returns (z, raw_p)."""
    se = math.sqrt(p0 * (1 - p0) / n) if n else 0.0
    if se == 0:
        return 0.0, 1.0
    z = (p_hat - p0) / se
    return round(z, 4), round(math.erfc(abs(z) / math.sqrt(2)), 6)


def bonferroni(pvals):
    m = max(1, len(pvals))
    return [round(min(1.0, p * m), 6) for p in pvals]


# ---------------------------------------------------------------- codebook

def build_codebook(vectors, k):
    centroids, labels = kmeans(vectors, k)
    return centroids, labels


def preservation(reps, vectors, k, perturb_fn, invariant_name="COMB"):
    """Fraction of symbols surviving a perturbation, with Wilson CI."""
    centroids, labels = build_codebook(vectors, k)
    kept = total = 0
    for adj, label in zip(reps, labels):
        q = perturb_fn(adj)
        v = invariants(q)[invariant_name]
        got = min(range(k), key=lambda c: distance(v, centroids[c]))
        kept += int(got == label)
        total += 1
    p = kept / total if total else 0.0
    lo, hi = wilson(kept, total)
    z, raw_p = binom_test(p, 1.0 / k, total)
    return {
        "K": k, "bits": round(math.log2(k), 3), "kept": kept, "total": total,
        "preservation": round(p, 4), "ci95": [lo, hi],
        "null_rate": round(1.0 / k, 4), "z_vs_null": z,
        "p_vs_null": raw_p,
    }


def balanced_codebook(vectors, k):
    """Strictly balanced codebook: split by projection quantile, never degenerate.

    Projection = mean direction of the normalised vectors (a stable global axis),
    ties broken by vector index. Each symbol receives floor(N/k) or ceil(N/k)
    codewords, so majority_baseline = ceil(N/k)/N and effective_K == k always.
    """
    n = len(vectors)
    dim = len(vectors[0])
    axis = tuple(sum(v[d] for v in vectors) / n for d in range(dim))
    proj = [sum(v[d] * axis[d] for d in range(dim)) for v in vectors]
    order = sorted(range(n), key=lambda i: (proj[i], i))
    labels = [0] * n
    for rank, idx in enumerate(order):
        labels[idx] = min(k - 1, rank * k // n)
    centroids = []
    for c in range(k):
        members = [vectors[i] for i in range(n) if labels[i] == c]
        centroids.append(tuple(sum(m[d] for m in members) / len(members)
                               for d in range(dim)))
    return centroids, labels


def score_balanced(original, perturbed, inv_names, ks=(2, 4)):
    """Like score_matrix but with the strictly balanced codebook."""
    from collections import Counter
    out = {}
    reps_count = len(original[inv_names[0]])
    for inv in inv_names:
        vecs, qvecs = original[inv], perturbed[inv]
        per = len(qvecs) // reps_count
        out[inv] = {}
        for k in ks:
            centroids, labels = balanced_codebook(vecs, k)
            sizes = sorted(Counter(labels).values(), reverse=True)
            majority = sizes[0] / len(labels)
            kept = total = 0
            for li, label in enumerate(labels):
                for qi in range(per):
                    v = qvecs[li * per + qi]
                    got = min(range(k), key=lambda c: distance(v, centroids[c]))
                    kept += int(got == label)
                    total += 1
            p = kept / total if total else 0.0
            lo, hi = wilson(kept, total)
            z, raw_p = binom_test(p, majority, total)
            out[inv]["K%d" % k] = {
                "K": k, "bits": round(math.log2(k), 3),
                "codebook": "BALANCED_QUANTILE", "kept": kept, "total": total,
                "preservation": round(p, 4), "ci95": [lo, hi],
                "effective_K": len(sizes), "cluster_sizes": sizes,
                "majority_baseline": round(majority, 4),
                "net_gain": round(p - majority, 4),
                "null_rate": round(1.0 / k, 4),
                "z_vs_majority": z, "p_vs_majority": raw_p,
            }
    return out


def score_matrix(original, perturbed, inv_names, ks=(2, 4)):
    """Score arbitrary perturbations with the corrected majority baseline.

    original:  {inv: [vector per representative]}
    perturbed: {inv: [vector per (rep, perturbation) pair]}, ordered rep-major.
    """
    out = {}
    reps_count = len(original[inv_names[0]])
    for inv in inv_names:
        vecs, qvecs = original[inv], perturbed[inv]
        per = len(qvecs) // reps_count
        assert per * reps_count == len(qvecs)
        out[inv] = {}
        for k in ks:
            centroids, labels = build_codebook(vecs, k)
            from collections import Counter
            sizes = sorted(Counter(labels).values(), reverse=True)
            effective_k = len(sizes)
            majority = sizes[0] / len(labels) if labels else 0.0
            kept = total = 0
            for li, label in enumerate(labels):
                for qi in range(per):
                    v = qvecs[li * per + qi]
                    got = min(range(k), key=lambda c: distance(v, centroids[c]))
                    kept += int(got == label)
                    total += 1
            p = kept / total if total else 0.0
            lo, hi = wilson(kept, total)
            z, raw_p = binom_test(p, majority, total)
            out[inv]["K%d" % k] = {
                "K": k, "bits": round(math.log2(k), 3), "kept": kept,
                "total": total, "preservation": round(p, 4), "ci95": [lo, hi],
                "effective_K": effective_k, "cluster_sizes": sizes,
                "majority_baseline": round(majority, 4),
                "net_gain": round(p - majority, 4),
                "null_rate": round(1.0 / k, 4),
                "z_vs_majority": z, "p_vs_majority": raw_p,
                "p_vs_null_uniform": binom_test(p, 1.0 / k, total)[1],
            }
    return out


def isolation_matrix(reps, inv_names, r=2, ks=(2, 4)):
    """Compute perturbed invariants ONCE, then score every invariant/K.

    Avoids recomputing Jacobi/BFS six times per perturbed graph.
    Returns {inv: {"K2":stat, "K4":stat}} with the C-1/C-3 isolation model.
    """
    n = len(reps[0])
    subsets = list(itertools.combinations(range(n), r))
    original = [invariants(a) for a in reps]
    perturbed = [invariants(isolate(a, s)) for a in reps for s in subsets]
    out = {}
    for inv in inv_names:
        vecs = [v[inv] for v in original]
        qvecs = [v[inv] for v in perturbed]
        out[inv] = {}
        for k in ks:
            centroids, labels = build_codebook(vecs, k)
            kept = total = 0
            idx = 0
            for label in labels:
                for _ in subsets:
                    got = min(range(k), key=lambda c: distance(qvecs[idx], centroids[c]))
                    kept += int(got == label)
                    total += 1
                    idx += 1
            from collections import Counter
            counts = Counter(labels)
            sizes = sorted(counts.values(), reverse=True)
            effective_k = len(sizes)
            majority = sizes[0] / len(labels) if labels else 0.0
            p = kept / total if total else 0.0
            lo, hi = wilson(kept, total)
            z, raw_p = binom_test(p, majority, total)
            out[inv]["K%d" % k] = {
                "K": k, "bits": round(math.log2(k), 3), "kept": kept,
                "total": total, "preservation": round(p, 4), "ci95": [lo, hi],
                "effective_K": effective_k,
                "cluster_sizes": sizes,
                "majority_baseline": round(majority, 4),
                "net_gain": round(p - majority, 4),
                "null_rate": round(1.0 / k, 4),
                "z_vs_majority": z, "p_vs_majority": raw_p,
                "p_vs_null_uniform": binom_test(p, 1.0 / k, total)[1],
            }
    return out


def selftest():
    checks = []
    r6 = reps_n6()
    checks.append(("n6_reps", len(r6) == 156, len(r6)))
    r7 = reps_n7_signature()
    checks.append(("n7_signature_classes", 900 <= len(r7) <= 1044, len(r7)))
    s8 = sample_graphs(8, 20, SEED)
    checks.append(("sample_8_unique", len(s8) == 20 and all(len(a) == 8 for a in s8), len(s8)))
    g = geometric_graphs(6, 20, SEED, 0.5)
    checks.append(("unit_disk_6", len(g) == 20, len(g)))
    checks.append(("wilson", wilson(97, 100)[0] > 0.9, wilson(97, 100)))
    checks.append(("binom", binom_test(0.9, 0.5, 100)[1] < 1e-10,
                   binom_test(0.9, 0.5, 100)))
    checks.append(("bonferroni", bonferroni([0.01, 0.04]) == [0.02, 0.08],
                   bonferroni([0.01, 0.04])))
    w = weighted_invariants(g[0], lambda i, j: 1.0)
    checks.append(("weighted_keys", set(w) == {"WLAM2", "WMOM", "WEFF"}, sorted(w)))
    for name, ok, val in checks:
        print("%-22s %s  %s" % (name, "PASS" if ok else "FAIL", val))
    return all(ok for _, ok, _ in checks)


if __name__ == "__main__":
    raise SystemExit(0 if selftest() else 1)
