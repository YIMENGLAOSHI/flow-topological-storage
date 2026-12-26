#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fstar_scale.py — C-13 临界量标度律（口径见同目录 METHOD.md，预言已封存）。

n=36/40 是本轮新增（严格 out-of-sample）；n=24/28/32 直接读 C-12 已封存结果，
**全部格子纳入、不做挑选**。回归 log k* ~ log n，按封存门槛 β>=0.70 且 R²>=0.50 判。
"""
from __future__ import annotations
import json
import math
import os
import sys

import networkx as nx
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
C12 = os.path.normpath(os.path.join(HERE, "..", "C12_规模收敛性", "RESULTS.json"))

K = 4
NS_NEW = (36, 40)
NS_OLD = (24, 28, 32)
DENSITY = 0.25
INVARIANTS = ("TRANS", "LAM2")
COUNT = 40
RET_MIN, NET_MIN = 0.50, 0.05
Z95 = 1.959963984540054
F_CEIL = 0.35
BETA_MIN = 0.70
R2_MIN = 0.50
MIN_USABLE = 6


def geom_family(n, density, seed0, count):
    out, rs = [], np.linspace(0.25, 1.2, 20)
    rng = np.random.default_rng(seed0)
    made = 0
    for seed in range(seed0, seed0 + count * 30):
        if made >= count:
            break
        pos = {i: rng.uniform(0, 1, 2) for i in range(n)}
        for r in rs:
            g = nx.random_geometric_graph(n, float(r), seed=seed, pos=pos)
            if g.number_of_nodes() != n:
                continue
            if abs(nx.density(g) - density) <= 0.05 and nx.is_connected(g):
                out.append(g)
                made += 1
                break
    return out


def inv(g, name):
    if name == "LAM2":
        lap = nx.normalized_laplacian_matrix(g).toarray().astype(float)
        ev = np.linalg.eigvalsh(lap)
        return float(ev[1]) if ev.size >= 2 else 0.0
    return float(nx.transitivity(g))


def labels_of(vals):
    v = np.asarray(vals, dtype=float)
    order = np.argsort(v, kind="stable")
    lab = np.empty(len(v), dtype=int)
    e = np.linspace(0, len(v), K + 1).astype(int)
    for i in range(K):
        lab[order[e[i]:e[i + 1]]] = i
    return lab


def wilson_lower(hits, total, z=Z95):
    if total == 0:
        return 0.0
    p = hits / total
    d = 1 + z * z / total
    c = p + z * z / (2 * total)
    m = z * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total))
    return (c - m) / d


def new_cell(n, name):
    graphs = geom_family(n, DENSITY, seed0=1000 + n * 10, count=COUNT)
    if len(graphs) < COUNT // 2:
        return {"n": n, "invariant": name, "error": "样本不足", "got": len(graphs)}
    vals = [inv(g, name) for g in graphs]
    lab = labels_of(vals)
    bounds = list(np.quantile(vals, np.linspace(0, 1, K + 1)[1:-1]))
    cnts = np.bincount(lab, minlength=K)
    eff_k = int((cnts > 0).sum())
    majority = float(cnts.max()) / len(lab)
    ks_pass, ks_tested = [], []
    for k in range(1, int(F_CEIL * n) + 1):
        hits = total = 0
        for i, g in enumerate(graphs):
            q = g.copy()
            q.remove_nodes_from(list(q.nodes())[:k])
            if q.number_of_nodes() < 2:
                continue
            v = inv(q, name)
            lb = min(max(int(np.searchsorted(bounds, v, side="right")), 0), K - 1)
            hits += int(lb == int(lab[i]))
            total += 1
        if total == 0:
            continue
        r = hits / total
        ks_tested.append(k)
        if eff_k == K and r >= RET_MIN and (r - majority) >= NET_MIN \
                and wilson_lower(hits, total) > majority:
            ks_pass.append(k)
    kstar = max(ks_pass) if ks_pass else None
    return {"n": n, "invariant": name, "effective_K": eff_k, "k_star": kstar,
            "f_star": (round(kstar / n, 4) if kstar else None),
            "at_grid_ceiling": bool(kstar is not None and ks_tested and kstar >= max(ks_tested)),
            "ks_tested": ks_tested, "ks_pass": ks_pass}


def from_c12():
    d = json.load(open(C12, encoding="utf-8"))
    out = []
    for c in d["cells"]:
        if c["n"] not in NS_OLD or "curve" not in c:
            continue
        kp = [p["k"] for p in c["curve"] if p["pass"]]
        tested = [p["k"] for p in c["curve"]]
        kstar = max(kp) if kp else None
        out.append({"n": c["n"], "invariant": c["invariant"], "source": "C-12 (sealed)",
                    "effective_K": c.get("effective_K"), "k_star": kstar,
                    "f_star": (round(kstar / c["n"], 4) if kstar else None),
                    "at_grid_ceiling": bool(kstar and kstar >= max(tested)),
                    "ks_tested": tested, "ks_pass": kp})
    return out


def ols(pairs):
    n = len(pairs)
    sx = sum(p[0] for p in pairs)
    sy = sum(p[1] for p in pairs)
    sxx = sum(p[0] ** 2 for p in pairs)
    sxy = sum(p[0] * p[1] for p in pairs)
    den = n * sxx - sx * sx
    if den == 0:
        return None, None, None
    b = (n * sxy - sx * sy) / den
    a = (sy - b * sx) / n
    ybar = sy / n
    ss_tot = sum((p[1] - ybar) ** 2 for p in pairs)
    ss_res = sum((p[1] - (a + b * p[0])) ** 2 for p in pairs)
    return b, (1 - ss_res / ss_tot if ss_tot else None), a


def main():
    old = from_c12()
    new = [new_cell(n, iv) for n in NS_NEW for iv in INVARIANTS]
    cells = old + new
    usable = [c for c in cells if c.get("k_star") and not c.get("at_grid_ceiling")]
    print("   格子总数 = %d（旧 %d + 新 %d）｜ 可用 %d" % (len(cells), len(old), len(new), len(usable)))
    for c in cells:
        tag = "参与" if c in usable else ("顶界剔除" if c.get("at_grid_ceiling") else "无过线剔除")
        print("      n=%-3d %-5s k*=%-5s f*=%-7s %s" % (c["n"], c["invariant"],
                                                        str(c.get("k_star")),
                                                        str(c.get("f_star")), tag))
    if len(usable) < MIN_USABLE:
        verdict, why = "NOT_ADJUDICABLE", "可用格 %d < %d" % (len(usable), MIN_USABLE)
        b = r2 = None
    else:
        b, r2, a = ols([(math.log(c["n"]), math.log(c["k_star"])) for c in usable])
        ok_b, ok_r = b >= BETA_MIN, r2 >= R2_MIN
        verdict = "supported" if (ok_b and ok_r) else "not_supported"
        why = "beta=%.3f (>=%.2f? %s) ｜ R2=%.3f (>=%.2f? %s)" % (
            b, BETA_MIN, ok_b, r2, R2_MIN, ok_r)
    print("\n   β(log k* ~ log n) = %s ｜ R² = %s ｜ 门槛 β>=%.2f 且 R²>=%.2f"
          % (None if b is None else round(b, 4), None if r2 is None else round(r2, 4),
             BETA_MIN, R2_MIN))
    print("   裁决 = %s （%s）" % (verdict, why))

    out = {"experiment": "C-13", "protocol": "METHOD.md (PREREGISTERED before run)",
           "sealed_claim": "P-2026-12-26-06",
           "seal_anchor": "github:YIMENGLAOSHI/heng:4f20941d2c1f800292634efb8228e1b00de75c74:ledger/blind.jsonl",
           "density": DENSITY, "K": K, "ns_old_from_c12": list(NS_OLD), "ns_new": list(NS_NEW),
           "thresholds": {"beta_min": BETA_MIN, "r2_min": R2_MIN, "min_usable": MIN_USABLE},
           "cells": cells,
           "usable": [{"n": c["n"], "invariant": c["invariant"], "k_star": c["k_star"],
                       "f_star": c["f_star"]} for c in usable],
           "regression": {"beta": (None if b is None else round(b, 4)),
                          "r2": (None if r2 is None else round(r2, 4)),
                          "n_points": len(usable)},
           "verdict": verdict, "reason": why}
    with open(os.path.join(HERE, "RESULTS.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("   写出 RESULTS.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
