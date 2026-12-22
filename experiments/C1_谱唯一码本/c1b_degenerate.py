#!/usr/bin/env python3
"""C-1b (exploratory, triggered by C-1 failure): can a DEGENERATE codebook
trade capacity for robustness?

C-1 showed the exact spectral fingerprint is fragile: after 30% vertex loss,
exact match falls to 1.45%. This script tests the standard engineering remedy
-- map many graph classes onto one symbol (redundancy) -- by grouping the 156
distinct n=6 fingerprints into K clusters and measuring whether cluster
membership survives vertex loss.

This is exploratory. It does NOT validate the product claim; it only decides
whether to continue down the redundancy route.
"""
import itertools
import json
import math

from c1_codebook import graphs, fingerprints, isolate, normalise, distance, UNLABELLED

N = 6


def kmeans(vectors, k, iterations=40):
    order = sorted(range(len(vectors)), key=lambda i: vectors[i][0])
    centroids = [vectors[order[round(i * (len(order) - 1) / (k - 1))]] for i in range(k)]
    labels = [0] * len(vectors)
    for _ in range(iterations):
        changed = False
        for i, v in enumerate(vectors):
            best = min(range(k), key=lambda c: distance(v, centroids[c]))
            if labels[i] != best:
                labels[i] = best
                changed = True
        dim = len(vectors[0])
        for c in range(k):
            members = [vectors[i] for i in range(len(vectors)) if labels[i] == c]
            if members:
                centroids[c] = tuple(sum(m[d] for m in members) / len(members)
                                     for d in range(dim))
        if not changed:
            break
    return centroids, labels


def main():
    reps, vecs = [], []
    seen = set()
    for adj in graphs(N):
        a, d, m = fingerprints(adj)
        key = (a, d)
        if key not in seen:
            seen.add(key)
            reps.append(adj)
            vecs.append(normalise(m))
    assert len(reps) == UNLABELLED[N]

    report = {"n": N, "classes": len(reps), "note": "exploratory; redundancy trade-off"}
    report["k_tests"] = []
    for k in (2, 4, 8, 16):
        centroids, labels = kmeans(vecs, k)
        row = {"K": k, "bits": round(math.log2(k), 3)}
        for name, r in (("one_vertex", 1), ("two_vertices", 2)):
            kept = total = 0
            for adj, label in zip(reps, labels):
                for subset in itertools.combinations(range(N), r):
                    a, d, m = fingerprints(isolate(adj, subset))
                    q = normalise(m)
                    got = min(range(k), key=lambda c: distance(q, centroids[c]))
                    total += 1
                    kept += int(got == label)
            row[name + "_preservation"] = round(kept / total, 4)
        report["k_tests"].append(row)
        print("K=%-3d bits=%-5s 1-vertex=%.4f  2-vertex=%.4f" %
              (k, row["bits"], row["one_vertex_preservation"],
               row["two_vertices_preservation"]))

    with open("results_c1b.json", "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    print("WROTE results_c1b.json")


if __name__ == "__main__":
    main()
