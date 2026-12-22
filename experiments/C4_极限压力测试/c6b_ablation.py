#!/usr/bin/env python3
"""C-6b ablation: is the weighted 2-bit signal topological or just a fixed label?"""
import argparse
import itertools
import json
import random

from fts_lab import reps_n6, isolate, weighted_invariants, balanced_codebook, wilson, binom_test, SEED
from c6_weighted import assign_weights, wfn_of, WEIGHTS


def score(original, perturbed, inv, k, seed_salt):
    vecs = [g[inv] for g in original]
    qvecs = [g[inv] for group in perturbed for g in group]
    per = len(perturbed[0])
    centroids, labels = balanced_codebook(vecs, k)
    from collections import Counter
    sizes = sorted(Counter(labels).values(), reverse=True)
    maj = sizes[0] / len(labels)
    kept = total = 0
    for li, lab in enumerate(labels):
        for qi in range(per):
            v = qvecs[li * per + qi]
            got = min(range(k), key=lambda c: sum((x - y) ** 2 for x, y in zip(v, centroids[c])) ** 0.5)
            kept += int(got == lab)
            total += 1
    p = kept / total
    lo, hi = wilson(kept, total)
    return {"preservation": round(p, 4), "ci95": [lo, hi],
            "majority_baseline": round(maj, 4),
            "net_gain": round(p - maj, 4),
            "p_vs_majority": binom_test(p, maj, total)[1]}


def run():
    reps = reps_n6()
    ws = [assign_weights(a, SEED + i) for i, a in enumerate(reps)]
    orig = [weighted_invariants(a, wfn_of(w)) for a, w in zip(reps, ws)]

    pert_fixed, pert_resampled = [], []
    for idx, (a, w) in enumerate(zip(reps, ws)):
        gf, gr = [], []
        for s in itertools.combinations(range(6), 1):
            aq = isolate(a, s)
            wq = {e: wt for e, wt in w.items() if e[0] not in s and e[1] not in s}
            gf.append(weighted_invariants(aq, wfn_of(wq)))
            # resample weights on surviving edges with a DIFFERENT seed
            rng = random.Random(SEED * 7 + idx * 31 + s[0])
            wr = {e: rng.choice(WEIGHTS) for e in wq}
            gr.append(weighted_invariants(aq, wfn_of(wr)))
        pert_fixed.append(gf)
        pert_resampled.append(gr)

    report = {"experiment": "C-6b", "n": 6, "target": "WMOM K=4, vertex_1",
              "seed": SEED, "conditions": {}, "verdict": {}}
    for name, pert in (("weights_fixed", pert_fixed),
                       ("weights_resampled_after_loss", pert_resampled)):
        report["conditions"][name] = score(orig, pert, "WMOM", 4, SEED)
        print(name, report["conditions"][name], flush=True)

    fixed = report["conditions"]["weights_fixed"]["preservation"]
    resamp = report["conditions"]["weights_resampled_after_loss"]["preservation"]
    report["verdict"] = {
        "signal_is_fixed_weight_label": fixed - resamp > 0.15,
        "residual_topological_signal": round(resamp - 0.25, 4),
        "claim": ("信号主要来自固定权重标签，不是拓扑鲁棒性" if fixed - resamp > 0.15
                  else "权重重采样后信号仍存活，拓扑本身有实质贡献"),
        "authorised_extrapolation": "仅 n=6、单顶点丢失、WMOM、网格权重；权重重采样是标签消融，非物理噪声模型",
    }
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="c6b.json")
    args = ap.parse_args()
    report = run()
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    print("VERDICT:", report["verdict"]["claim"])
    print("WROTE", args.out)


if __name__ == "__main__":
    main()
