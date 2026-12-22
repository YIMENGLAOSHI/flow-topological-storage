#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""run_all.py — one-command reproduction of every experiment in this repo.

Usage (from repo root):
    pip install -r requirements.txt
    python run_all.py

Runs, in order:
  1. experiments/C1_谱唯一码本/c1_codebook.py      (~10 s, stdlib only)
  2. experiments/C1_谱唯一码本/c1b_degenerate.py    (~5 s)
  3. experiments/C3_不变量筛选/c3_invariants.py     (~15 s)
  4. experiments/C4_极限压力测试/fts_lab.py         (selftest)
  5. experiments/C4_极限压力测试/c4_scale.py        (~2 min)
  6. experiments/C4_极限压力测试/c5_perturbation.py (~1 min)
  7. experiments/C4_极限压力测试/c6_weighted.py     (~1 min)
  8. experiments/C4_极限压力测试/c6b_ablation.py    (~1 min)
  9. experiments/C4_极限压力测试/c7_balanced.py     (~1 min)
 10. experiments/C4_极限压力测试/c8_stress_balanced.py (~2 min)
 11. experiments/C9_标准方法极限/c9a_uniqueness.py  (~1 min)
 12. experiments/C9_标准方法极限/c9b_robustness.py  (~2 min)
 13. experiments/C9_标准方法极限/c9c_invariant_ablation.py (~3 min)

Every script is deterministic (fixed seeds). Each writes its own results JSON
next to itself. Exit code 0 = all scripts finished; individual scientific
verdicts live in the JSON/RESULTS.md files and are not pass/fail of this runner.
"""
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))

STEPS = [
    ("C1 codebook", "experiments/C1_谱唯一码本", "c1_codebook.py", ["--out", "results.json"]),
    ("C1b degenerate", "experiments/C1_谱唯一码本", "c1b_degenerate.py", []),
    ("C3 invariants", "experiments/C3_不变量筛选", "c3_invariants.py", ["--out", "results_c3.json"]),
    ("C4 lab selftest", "experiments/C4_极限压力测试", "fts_lab.py", []),
    ("C4 scale", "experiments/C4_极限压力测试", "c4_scale.py", ["--out", "c4.json"]),
    ("C5 perturbation", "experiments/C4_极限压力测试", "c5_perturbation.py", ["--out", "c5.json"]),
    ("C6 weighted", "experiments/C4_极限压力测试", "c6_weighted.py", ["--out", "c6.json"]),
    ("C6b ablation", "experiments/C4_极限压力测试", "c6b_ablation.py", ["--out", "c6b.json"]),
    ("C7 balanced", "experiments/C4_极限压力测试", "c7_balanced.py", ["--out", "c7.json"]),
    ("C8 stress balanced", "experiments/C4_极限压力测试", "c8_stress_balanced.py", ["--out", "c8.json"]),
    ("C9a uniqueness", "experiments/C9_标准方法极限", "c9a_uniqueness.py", []),
    ("C9b robustness", "experiments/C9_标准方法极限", "c9b_robustness.py", []),
    ("C9c ablation", "experiments/C9_标准方法极限", "c9c_invariant_ablation.py", []),
]


def main():
    failures = []
    for i, (name, cwd, script, args) in enumerate(STEPS, 1):
        path = os.path.join(ROOT, cwd)
        cmd = [sys.executable, script] + args
        print("\n[%2d/%d] %s :: %s" % (i, len(STEPS), name, script), flush=True)
        r = subprocess.run(cmd, cwd=path)
        if r.returncode != 0:
            failures.append(name)
            print("  -> FAILED (exit %d)" % r.returncode, flush=True)
        else:
            print("  -> ok", flush=True)
    print("\n=== run_all finished: %d/%d ok ===" % (len(STEPS) - len(failures), len(STEPS)))
    if failures:
        print("failed:", failures)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
