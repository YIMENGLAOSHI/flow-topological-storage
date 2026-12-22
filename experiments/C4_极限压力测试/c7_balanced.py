#!/usr/bin/env python3
"""C-7: re-test the 1-bit claim with a strictly balanced codebook.

This is the most favourable re-test of the core product claim: every symbol
carries the same number of codewords, so a constant-guess baseline cannot win.
"""
import argparse
import itertools
import json

from fts_lab import (reps_n6, invariants, isolate, balanced_codebook,
                     score_balanced, bonferroni, SEED)

INVARIANTS = ("MOM", "DEG", "LAM2", "WIEN", "H0", "COMB")
THRESHOLD = 0.50


def run():
    reps = reps_n6()
    original = {inv: [invariants(a)[inv] for a in reps] for inv in INVARIANTS}
    report = {"experiment": "C-7", "seed": SEED, "n": 6, "reps": len(reps),
              "codebook": "BALANCED_QUANTILE", "conditions": [],
              "verdict": {}}

    for r in (1, 2):
        pert_graphs = [[isolate(a, s)
                        for s in itertools.combinations(range(6), r)] for a in reps]
        perturbed = {inv: [invariants(q)[inv] for group in pert_graphs for q in group]
                     for inv in INVARIANTS}
        scores = score_balanced(original, perturbed, INVARIANTS, ks=(2, 4))
        pvals = [scores[i]["K4"]["p_vs_majority"] for i in INVARIANTS]
        for inv, p in zip(INVARIANTS, bonferroni(pvals)):
            scores[inv]["K4"]["p_bonferroni"] = p
        row = {"condition": "vertex_%d" % r,
               "perturbations_per_graph": len(pert_graphs[0]),
               "invariants": scores, "COMB_K2": scores["COMB"]["K2"],
               "COMB_K4": scores["COMB"]["K4"]}
        report["conditions"].append(row)
        print("vertex_%d  COMB-K2=%.4f (net %+.4f, maj %.4f)  COMB-K4=%.4f (net %+.4f, maj %.4f)" %
              (r, row["COMB_K2"]["preservation"], row["COMB_K2"]["net_gain"],
               row["COMB_K2"]["majority_baseline"],
               row["COMB_K4"]["preservation"], row["COMB_K4"]["net_gain"],
               row["COMB_K4"]["majority_baseline"]), flush=True)

    c2 = report["conditions"][0]["COMB_K2"]
    c4 = report["conditions"][0]["COMB_K4"]
    report["verdict"] = {
        "H_C7a_one_bit_balanced": c2["preservation"] >= THRESHOLD and c2["net_gain"] >= 0.05,
        "H_C7b_two_bit_balanced": c4["preservation"] >= THRESHOLD and c4["net_gain"] >= 0.05,
        "core_claim_status": (
            "1 比特在平衡码本下成立" if c2["preservation"] >= THRESHOLD and c2["net_gain"] >= 0.05
            else "1 比特声明被降级：平衡码本下保持率未超过平衡基线"),
        "one_vertex_COMB_K2": c2,
        "one_vertex_COMB_K4": c4,
        "authorised_extrapolation": "仅 n=6 全图、孤立顶点扰动、六种既定不变量",
    }
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="c7.json")
    args = ap.parse_args()
    report = run()
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    print("VERDICT:", report["verdict"]["core_claim_status"])
    print("WROTE", args.out)


if __name__ == "__main__":
    main()
