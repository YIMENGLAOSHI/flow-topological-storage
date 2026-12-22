#!/usr/bin/env python3
"""C-8: all perturbation types re-tested with the strictly balanced codebook."""
import argparse
import itertools
import json

from fts_lab import (reps_n6, invariants, isolate, delete_edges, add_edges,
                     gaussian_noise, score_balanced, SEED)

INVARIANTS = ("MOM", "DEG", "LAM2", "WIEN", "H0", "COMB")
THRESHOLD = 0.50


def run():
    reps = reps_n6()
    original = {inv: [invariants(a)[inv] for a in reps] for inv in INVARIANTS}
    report = {"experiment": "C-8", "seed": SEED, "n": 6,
              "codebook": "BALANCED_QUANTILE", "conditions": [],
              "verdict": {}}

    ops = [
        ("vertex_1", lambda a, i: [isolate(a, s)
                                   for s in itertools.combinations(range(6), 1)]),
        ("vertex_2", lambda a, i: [isolate(a, s)
                                   for s in itertools.combinations(range(6), 2)]),
        ("edge_delete_1", lambda a, i: [delete_edges(a, 1, SEED + i)]),
        ("edge_delete_2", lambda a, i: [delete_edges(a, 2, SEED + i)]),
        ("edge_add_1", lambda a, i: [add_edges(a, 1, SEED + i)]),
        ("edge_add_2", lambda a, i: [add_edges(a, 2, SEED + i)]),
    ]
    for name, fn in ops:
        groups = [fn(a, i) for i, a in enumerate(reps)]
        perturbed = {inv: [invariants(q)[inv] for g in groups for q in g]
                     for inv in INVARIANTS}
        scores = score_balanced(original, perturbed, INVARIANTS, ks=(2, 4))
        row = {"condition": name, "invariants": scores,
               "COMB_K2": scores["COMB"]["K2"], "COMB_K4": scores["COMB"]["K4"]}
        report["conditions"].append(row)
        print("%-16s K2=%.4f net=%+.4f | K4=%.4f net=%+.4f" %
              (name, row["COMB_K2"]["preservation"], row["COMB_K2"]["net_gain"],
               row["COMB_K4"]["preservation"], row["COMB_K4"]["net_gain"]),
              flush=True)

    for sigma in (0.05, 0.10, 0.20, 0.40):
        perturbed = {inv: [gaussian_noise(v, sigma, SEED + i)
                           for i, v in enumerate(original[inv])]
                     for inv in INVARIANTS}
        scores = score_balanced(original, perturbed, INVARIANTS, ks=(2, 4))
        name = "feature_noise_%.2f" % sigma
        row = {"condition": name, "invariants": scores,
               "COMB_K2": scores["COMB"]["K2"], "COMB_K4": scores["COMB"]["K4"]}
        report["conditions"].append(row)
        print("%-16s K2=%.4f net=%+.4f | K4=%.4f net=%+.4f" %
              (name, row["COMB_K2"]["preservation"], row["COMB_K2"]["net_gain"],
               row["COMB_K4"]["preservation"], row["COMB_K4"]["net_gain"]),
              flush=True)

    def survives(r, k):
        return (r["preservation"] >= THRESHOLD and r["net_gain"] >= 0.05
                and r["effective_K"] == k)

    report["verdict"] = {
        "K2_survivors": [c["condition"] for c in report["conditions"]
                         if survives(c["COMB_K2"], 2)],
        "K4_survivors": [c["condition"] for c in report["conditions"]
                         if survives(c["COMB_K4"], 4)],
        "any_four_bit": any(
            survives(r, 4)
            for c in report["conditions"]
            for inv in c["invariants"].values()
            for r in [inv["K4"]]),
        "claim": "平衡码本下逐一列出真正存活的扰动类型，其余一律声明失败",
    }
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="c8.json")
    args = ap.parse_args()
    report = run()
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    print("VERDICT:", json.dumps(report["verdict"], ensure_ascii=False))
    print("WROTE", args.out)


if __name__ == "__main__":
    main()
