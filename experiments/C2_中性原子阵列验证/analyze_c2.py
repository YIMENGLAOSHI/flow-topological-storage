#!/usr/bin/env python3
"""C-2 external-data analyser (FTS-PROTO-0.3) with G1/G2/G3 verdicts.

Reads raw CSV, emits an immutable-style receipt. NEVER fabricates data.
With no valid rows it returns INSUFFICIENT_DATA / EXTERNAL_NOT_RUN.

预注册阈值 (决策备忘录 §4, 冻结):
  G1 保持率  : one_loss (2bit, <=14% loss) preservation >= 0.50
               AND net_gain >= 0.05 AND effective_K>=2 AND CI_low > majority_baseline
  G2 可控写入: write_target hit_rate >= 3*random_baseline AND binomial p < 0.01
  G3 降级模式: two_loss (1bit, <=33% loss) preservation >= 0.60
  读出门禁  : baseline accuracy >= 0.95
码本健康度 (C-009, 强制): effective_K / majority_baseline / net_gain
"""
import argparse
import csv
import json
import math
import statistics
import sys
from collections import Counter

CONDITIONS = ("baseline", "one_loss", "two_loss", "write_target")
MIN_SAMPLES = 100
MIN_SAMPLES_WRITE = 50
BASELINE_MIN = 0.95
G1_PRES_MIN = 0.50
G1_NET_MIN = 0.05
G3_PRES_MIN = 0.60
SIGMA_MIN = 3.0
FIELDS = ("run_id", "condition", "symbol_written", "symbol_read",
          "readout_confidence", "sigma_separation", "atom_count",
          "timestamp", "notes")


def load(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != list(FIELDS):
            raise SystemExit("CSV header mismatch; expected: %s" % ",".join(FIELDS))
        rows = [r for r in reader if r.get("condition") in CONDITIONS]
    return rows


def wilson_ci_low(p, n):
    if n == 0:
        return 0.0
    z = 1.96
    denom = 1 + z * z / n
    center = p + z * z / (2 * n)
    margin = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (center - margin) / denom


def codebook_health(rows):
    """effective_K / majority_baseline from symbol_written distribution."""
    labels = [r.get("symbol_written", "") for r in rows]
    if not labels:
        return 0, 0.0
    c = Counter(labels)
    eff = sum(1 for v in c.values() if v > 0)
    maj = max(c.values()) / len(labels)
    return eff, maj


def preservation(rows):
    if not rows:
        return None, 0, 0
    hits = sum(1 for r in rows if r["symbol_written"] == r["symbol_read"])
    return hits / len(rows), hits, len(rows)


def analyse(rows):
    groups = {c: [r for r in rows if r["condition"] == c] for c in CONDITIONS}
    counts = {c: len(v) for c, v in groups.items()}
    result = {
        "protocol": "FTS-PROTO-0.3",
        "experiment": "C-2 external atomic-array validation (G1/G2/G3)",
        "sample_counts": counts,
        "scope": "external platform measurement; status reflects supplied CSV only",
    }
    need = {c: MIN_SAMPLES for c in ("baseline", "one_loss", "two_loss")}
    need["write_target"] = MIN_SAMPLES_WRITE
    if any(counts[c] < need[c] for c in need):
        result.update({
            "status": "EXTERNAL_NOT_RUN",
            "verdict": "INSUFFICIENT_DATA",
            "reason": "required samples: %s" % need,
        })
        return result

    base_rows = groups["baseline"]
    accuracy = sum(r["symbol_written"] == r["symbol_read"] for r in base_rows) / len(base_rows)

    p1, h1, n1 = preservation(groups["one_loss"])
    p2, h2, n2 = preservation(groups["two_loss"])
    effK, maj = codebook_health(groups["one_loss"] + groups["two_loss"])
    net_gain = (p1 - maj) if p1 is not None else None
    ci_low = wilson_ci_low(p1, n1)

    # G2 controllable write
    wr = groups["write_target"]
    w_hits = sum(r["symbol_written"] == r["symbol_read"] for r in wr)
    w_rate = w_hits / len(wr)
    targets = set(r["symbol_written"] for r in wr)
    rand_base = 1.0 / len(targets) if targets else 1.0
    mu = rand_base * len(wr)
    sd = math.sqrt(max(len(wr) * rand_base * (1 - rand_base), 1e-12))
    z = (w_hits - mu) / sd
    p_write = math.erfc(abs(z) / math.sqrt(2))
    g2_pass = (w_rate >= 3 * rand_base) and (p_write < 0.01)

    sigmas = []
    for r in rows:
        try:
            sigmas.append(float(r.get("sigma_separation", "")))
        except (TypeError, ValueError):
            continue
    sigma_median = statistics.median(sigmas) if sigmas else None

    g1_pass = (p1 is not None and p1 >= G1_PRES_MIN
               and net_gain is not None and net_gain >= G1_NET_MIN
               and effK >= 2 and ci_low > maj)
    g3_pass = p2 is not None and p2 >= G3_PRES_MIN

    result.update({
        "baseline_accuracy": round(accuracy, 4),
        "one_loss_preservation": round(p1, 4),
        "two_loss_preservation": round(p2, 4),
        "codebook_health": {
            "effective_K": effK,
            "majority_baseline": round(maj, 4),
            "net_gain": round(net_gain, 4) if net_gain is not None else None,
            "wilson_ci_low": round(ci_low, 4),
        },
        "g2_write": {
            "hit_rate": round(w_rate, 4),
            "random_baseline": round(rand_base, 4),
            "p_value_approx": round(p_write, 6),
            "n_targets": len(targets),
        },
        "sigma_separation_median": round(sigma_median, 4) if sigma_median else None,
        "thresholds": {
            "baseline_accuracy": BASELINE_MIN,
            "G1_preservation": G1_PRES_MIN,
            "G1_net_gain": G1_NET_MIN,
            "G1_ci_low_gt_majority": True,
            "G3_preservation": G3_PRES_MIN,
            "G2_hit_rate_vs_random": 3.0,
            "G2_p_value": 0.01,
            "sigma_separation": SIGMA_MIN,
        },
    })

    if accuracy < BASELINE_MIN:
        result.update({"status": "FAIL", "verdict": "FAIL_READOUT",
                       "G1": False, "G2": False, "G3": False})
    else:
        g1 = "PASS" if g1_pass else "FAIL"
        g2 = "PASS" if g2_pass else "FAIL"
        g3 = "PASS" if g3_pass else "FAIL"
        overall = "PASS" if (g1_pass and g2_pass) else "FAIL"
        result.update({
            "status": overall,
            "verdict": "G1_%s_G2_%s_G3_%s" % (g1, g2, g3),
            "G1": g1_pass, "G2": g2_pass, "G3": g3_pass,
            "go_no_go": ("GO" if (g1_pass and g2_pass) else
                         ("NO_GO" if not (g1_pass or g2_pass) else "HOLD")),
        })
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data_template.csv")
    ap.add_argument("--out")
    args = ap.parse_args()
    result = analyse(load(args.data))
    text = json.dumps(result, ensure_ascii=False, indent=2)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(text + "\n")
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
