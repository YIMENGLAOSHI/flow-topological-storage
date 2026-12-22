#!/usr/bin/env python3
"""C-4: does the 1-bit ceiling survive larger n and physical graph families?"""
import argparse
import json
import time

from fts_lab import (reps_n6, reps_n7_signature, sample_graphs,
                     geometric_graphs, isolation_matrix, bonferroni, SEED)

INVARIANTS = ("MOM", "DEG", "LAM2", "WIEN", "H0", "COMB")
THRESHOLD = 0.50


def run():
    families = [
        ("n6_all", "EXHAUSTIVE", reps_n6(),
         "156 unlabelled reps, proven at n<=6"),
        ("n7_sig", "SIGNATURE_CLASSES", reps_n7_signature(),
         "2^21 labelled -> charpoly+degree signature classes (not proven isomorphism classes)"),
        ("n8_sample", "SAMPLED", sample_graphs(8, 400, SEED),
         "400 G(8,0.5) fixed-seed samples; 2^28 exhaustive out of scope"),
    ]
    for radius in (0.35, 0.50, 0.65):
        families.append((
            "n6_udisk_r%.2f" % radius, "GEOMETRIC_SAMPLED",
            geometric_graphs(6, 200, SEED + int(radius * 100), radius),
            "200 unit-disk samples on [0,1]^2, r=%.2f" % radius))
    for radius in (0.35, 0.50, 0.65):
        families.append((
            "n8_udisk_r%.2f" % radius, "GEOMETRIC_SAMPLED",
            geometric_graphs(8, 200, SEED + int(radius * 100) + 7, radius),
            "200 unit-disk samples on [0,1]^2, r=%.2f" % radius))

    report = {"experiment": "C-4", "seed": SEED, "threshold": THRESHOLD,
              "families": [], "verdict": {}}
    breakthroughs = []
    for name, label, reps, note in families:
        t0 = time.time()
        scores = isolation_matrix(reps, INVARIANTS, r=2, ks=(2, 4))
        pvals = [scores[i]["K4"]["p_vs_majority"] for i in INVARIANTS]
        corrected = bonferroni(pvals)
        for inv, p in zip(INVARIANTS, corrected):
            scores[inv]["K4"]["p_bonferroni"] = p
            r = scores[inv]["K4"]
            if (r["preservation"] >= THRESHOLD
                    and r["effective_K"] == 4
                    and r["net_gain"] >= 0.05
                    and r["ci95"][0] > r["majority_baseline"]
                    and p < 0.05):
                breakthroughs.append((name, inv, r["preservation"]))
        row = {"name": name, "label": label, "count": len(reps),
               "note": note, "invariants": scores,
               "seconds": round(time.time() - t0, 1)}
        report["families"].append(row)
        k2 = scores["COMB"]["K2"]["preservation"]
        best4 = max(scores[i]["K4"]["preservation"] for i in INVARIANTS)
        print("%-16s n=%4d  COMB-K2=%.4f  best-K4=%.4f  %5.1fs" %
              (name, len(reps), k2, best4, row["seconds"]), flush=True)

    report["verdict"] = {
        "H_C4a_breakthrough": bool(breakthroughs),
        "H_C4b_ceiling": not breakthroughs,
        "breakthroughs": breakthroughs,
        "claim": ("存在规模/图族使 2 比特达标" if breakthroughs else
                  "1 比特上限在 n=6/7/8 与全图/几何图族下均未被突破"),
        "authorised_extrapolation": (
            "仅覆盖本实验图集与孤立顶点扰动；n=7 为签名类，n=8 为采样，几何图为粗模型"),
    }
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="c4.json")
    args = ap.parse_args()
    report = run()
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    print("VERDICT:", json.dumps(report["verdict"], ensure_ascii=False))
    print("WROTE", args.out)


if __name__ == "__main__":
    main()
