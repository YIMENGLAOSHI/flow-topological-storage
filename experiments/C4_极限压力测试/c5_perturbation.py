#!/usr/bin/env python3
"""C-5: which perturbation types does the 1-bit symbol actually survive?"""
import argparse
import itertools
import json

from fts_lab import (reps_n6, invariants, delete_edges, add_edges,
                     gaussian_noise, score_matrix, bonferroni, SEED)

INVARIANTS = ("MOM", "DEG", "LAM2", "WIEN", "H0", "COMB")
TYPES = [
    ("vertex_1", 1, None), ("vertex_2", 2, None),
    ("edge_delete_1", None, ("del", 1)), ("edge_delete_2", None, ("del", 2)),
    ("edge_add_1", None, ("add", 1)), ("edge_add_2", None, ("add", 2)),
]
NOISES = (0.05, 0.10, 0.20, 0.40)
THRESHOLD = 0.50


def is_breakthrough(r, k_request):
    return (r["preservation"] >= THRESHOLD
            and r["effective_K"] == k_request
            and r["net_gain"] >= 0.05
            and r["ci95"][0] > r["majority_baseline"])


def run():
    reps = reps_n6()
    original = {inv: [invariants(a)[inv] for a in reps] for inv in INVARIANTS}
    report = {"experiment": "C-5", "seed": SEED, "n": 6,
              "reps": len(reps), "conditions": [], "verdict": {}}

    for name, r, op in TYPES:
        if op is None:
            pert = [[invariants(q) for q in
                     [__import__("fts_lab").isolate(a, s)
                      for s in itertools.combinations(range(6), r)]]
                    for a in reps]
        else:
            kind, k = op
            fn = delete_edges if kind == "del" else add_edges
            pert = [[invariants(fn(a, k, SEED + idx))] for idx, a in enumerate(reps)]
        per = len(pert[0])
        perturbed = {inv: [vec[inv] for group in pert for vec in group]
                     for inv in INVARIANTS}
        scores = score_matrix(original, perturbed, INVARIANTS, ks=(2, 4))
        pvals = [scores[i]["K4"]["p_vs_majority"] for i in INVARIANTS]
        for inv, p in zip(INVARIANTS, bonferroni(pvals)):
            scores[inv]["K4"]["p_bonferroni"] = p
        row = {"type": name, "perturbations_per_graph": per,
               "invariants": scores,
               "K2_COMB": scores["COMB"]["K2"],
               "K4_COMB": scores["COMB"]["K4"]}
        report["conditions"].append(row)
        print("%-16s per=%2d  COMB-K2=%.4f (net %+.4f)  COMB-K4=%.4f (net %+.4f)" %
              (name, per,
               row["K2_COMB"]["preservation"], row["K2_COMB"]["net_gain"],
               row["K4_COMB"]["preservation"], row["K4_COMB"]["net_gain"]),
              flush=True)

    # Noise acts directly on the feature vector, not the graph structure
    for sigma in NOISES:
        perturbed = {inv: [gaussian_noise(v, sigma, SEED + i)
                           for i, v in enumerate(original[inv])]
                     for inv in INVARIANTS}
        scores = score_matrix(original, perturbed, INVARIANTS, ks=(2, 4))
        row = {"type": "feature_noise_%.2f" % sigma,
               "perturbations_per_graph": 1, "invariants": scores,
               "K2_COMB": scores["COMB"]["K2"],
               "K4_COMB": scores["COMB"]["K4"]}
        report["conditions"].append(row)
        print("%-16s per= 1  COMB-K2=%.4f (net %+.4f)  COMB-K4=%.4f (net %+.4f)" %
              (row["type"],
               row["K2_COMB"]["preservation"], row["K2_COMB"]["net_gain"],
               row["K4_COMB"]["preservation"], row["K4_COMB"]["net_gain"]),
              flush=True)

    survivors = [c["type"] for c in report["conditions"]
                 if is_breakthrough(c["K2_COMB"], 2)]
    report["verdict"] = {
        "H_C5a_broad_robustness": len(survivors) >= 5,
        "H_C5b_narrow_robustness": len(survivors) < 5,
        "one_bit_survives": survivors,
        "one_bit_fails": [c["type"] for c in report["conditions"]
                          if c["type"] not in survivors],
        "any_two_bit_breakthrough": any(
            is_breakthrough(r, 4)
            for c in report["conditions"]
            for by_k in c["invariants"].values()
            for r in [by_k["K4"]]),
        "claim": ("1 比特在多数扰动下存活" if len(survivors) >= 5 else
                  "1 比特只在少数扰动下存活，产品必须声明扰动范围"),
    }
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="c5.json")
    args = ap.parse_args()
    report = run()
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    print("VERDICT:", json.dumps(report["verdict"], ensure_ascii=False))
    print("WROTE", args.out)


if __name__ == "__main__":
    main()
