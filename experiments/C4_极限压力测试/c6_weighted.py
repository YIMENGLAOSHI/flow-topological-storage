#!/usr/bin/env python3
"""C-6: formal test of C-007 -- can weighted edges push 2 bits past baseline?"""
import argparse
import itertools
import json
import random

from fts_lab import (reps_n6, isolate, weighted_invariants,
                     balanced_codebook, score_balanced, wilson,
                     binom_test, SEED)

WEIGHTS = (0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0)
INVARIANTS = ("WLAM2", "WMOM", "WEFF")
THRESHOLD = 0.50


def assign_weights(adj, seed):
    rng = random.Random(seed)
    w = {}
    for i in range(len(adj)):
        for j in range(i + 1, len(adj)):
            if adj[i][j]:
                w[(i, j)] = rng.choice(WEIGHTS)
    return w


def wfn_of(w):
    return lambda i, j: w[(i, j)] if (i, j) in w else w[(j, i)]


def score(groups_orig, groups_pert, inv_name, k):
    """Score weighted invariants using the balanced codebook."""
    vecs = [g[inv_name] for g in groups_orig]
    qvecs = [g[inv_name] for group in groups_pert for g in group]
    per = len(groups_pert[0])
    centroids, labels = balanced_codebook(vecs, k)
    from collections import Counter
    sizes = sorted(Counter(labels).values(), reverse=True)
    majority = sizes[0] / len(labels)
    kept = total = 0
    for li, label in enumerate(labels):
        for qi in range(per):
            v = qvecs[li * per + qi]
            got = min(range(k), key=lambda c: sum((x - y) ** 2 for x, y in zip(v, centroids[c])) ** 0.5)
            kept += int(got == label)
            total += 1
    p = kept / total
    lo, hi = wilson(kept, total)
    z, raw_p = binom_test(p, majority, total)
    return {"K": k, "preservation": round(p, 4), "ci95": [lo, hi],
            "effective_K": len(sizes), "cluster_sizes": sizes,
            "majority_baseline": round(majority, 4),
            "net_gain": round(p - majority, 4),
            "p_vs_majority": raw_p, "kept": kept, "total": total}


def run():
    reps = reps_n6()
    weights = [assign_weights(a, SEED + i) for i, a in enumerate(reps)]
    original = [weighted_invariants(a, wfn_of(w)) for a, w in zip(reps, weights)]
    report = {"experiment": "C-6", "hypothesis": "C-007", "seed": SEED,
              "n": 6, "weights": list(WEIGHTS), "codebook": "BALANCED_QUANTILE",
              "conditions": [], "verdict": {}}

    for r in (1, 2):
        pert = []
        for idx, (a, w) in enumerate(zip(reps, weights)):
            group = []
            for s in itertools.combinations(range(6), r):
                aq = isolate(a, s)
                wq = {e: wt for e, wt in w.items()
                      if e[0] not in s and e[1] not in s}
                group.append(weighted_invariants(aq, wfn_of(wq)))
            pert.append(group)
        row = {"condition": "vertex_%d" % r, "invariants": {}}
        for inv in INVARIANTS:
            row["invariants"][inv] = {
                "K2": score(original, pert, inv, 2),
                "K4": score(original, pert, inv, 4)}
        report["conditions"].append(row)
        print("vertex_%d:" % r, flush=True)
        for inv in INVARIANTS:
            k2, k4 = row["invariants"][inv]["K2"], row["invariants"][inv]["K4"]
            print("  %-5s K2=%.4f (net %+.4f) K4=%.4f (net %+.4f)" %
                  (inv, k2["preservation"], k2["net_gain"],
                   k4["preservation"], k4["net_gain"]), flush=True)

    best = 0.0
    for c in report["conditions"]:
        for inv in INVARIANTS:
            best = max(best, c["invariants"][inv]["K4"]["preservation"])
    report["verdict"] = {
        "H_C007_supported": best >= THRESHOLD,
        "best_K4_preservation": round(best, 4),
        "claim": ("加权把 2 比特推过 50%" if best >= THRESHOLD else
                  "加权未能把 2 比特推过 50%；C-007 被证伪或降级"),
        "authorised_extrapolation": (
            "权重为固定网格随机分配、写入端已知；不等于真实 Rydberg 相互作用的 1/r^6 权重"),
    }
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="c6.json")
    args = ap.parse_args()
    report = run()
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    print("VERDICT:", report["verdict"]["claim"])
    print("WROTE", args.out)


if __name__ == "__main__":
    main()
