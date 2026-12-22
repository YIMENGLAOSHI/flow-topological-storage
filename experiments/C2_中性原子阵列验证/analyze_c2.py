#!/usr/bin/env python3
"""C-2 external-data analyser. Reads raw CSV, emits an immutable-style receipt.

This script NEVER fabricates data. With no valid rows it returns
INSUFFICIENT_DATA / EXTERNAL_NOT_RUN. Thresholds are fixed by PREREGISTRATION.md.
"""
import argparse
import csv
import json
import statistics
import sys

CONDITIONS = ("baseline", "one_loss", "two_loss")
MIN_SAMPLES = 100
BASELINE_MIN = 0.95
PRESERVATION_MIN = 0.50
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


def analyse(rows):
    groups = {c: [r for r in rows if r["condition"] == c] for c in CONDITIONS}
    counts = {c: len(v) for c, v in groups.items()}
    result = {
        "protocol": "FTS-PROTO-0.1",
        "experiment": "C-2 external atomic-array validation",
        "sample_counts": counts,
        "scope": "external platform measurement; status reflects supplied CSV only",
    }
    if any(counts[c] < MIN_SAMPLES for c in CONDITIONS):
        result.update({
            "status": "EXTERNAL_NOT_RUN",
            "verdict": "INSUFFICIENT_DATA",
            "reason": "each condition requires >= %d valid rows" % MIN_SAMPLES,
        })
        return result

    baseline = groups["baseline"]
    accuracy = sum(int(r["symbol_written"]) == int(r["symbol_read"])
                   for r in baseline) / len(baseline)
    two = groups["two_loss"]
    preservation = sum(int(r["symbol_written"]) == int(r["symbol_read"])
                       for r in two) / len(two)
    sigmas = []
    for r in rows:
        try:
            sigmas.append(float(r.get("sigma_separation", "")))
        except (TypeError, ValueError):
            continue
    sigma_median = statistics.median(sigmas) if sigmas else None

    result.update({
        "baseline_accuracy": round(accuracy, 4),
        "two_atom_loss_preservation": round(preservation, 4),
        "sigma_separation_median": round(sigma_median, 4) if sigma_median else None,
        "thresholds": {
            "baseline_accuracy": BASELINE_MIN,
            "two_atom_loss_preservation": PRESERVATION_MIN,
            "sigma_separation": SIGMA_MIN,
        },
    })
    if accuracy < BASELINE_MIN:
        result.update({"status": "FAIL", "verdict": "FAIL_READOUT"})
    elif preservation < PRESERVATION_MIN:
        result.update({"status": "FAIL", "verdict": "FAIL"})
    elif sigma_median is None or sigma_median < SIGMA_MIN:
        result.update({"status": "FAIL", "verdict": "FAIL_SEPARATION"})
    else:
        result.update({"status": "PASS", "verdict": "PASS"})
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
