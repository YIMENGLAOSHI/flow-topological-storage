#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fstar_scale2.py — C-14 比例律两侧检验（口径见同目录 METHOD.md，预言已封存）。

与 C-13 的唯一差别是**判据改成两侧带**，以及新增 n=44/48。
格子来源全部可追溯：C-12 六格、C-13 四格（各自 RESULTS.json 里读，不重算不改写）、
本轮新跑四格。合计 14 格，全部纳入、不做挑选。
"""
from __future__ import annotations
import json
import math
import os
import sys

import networkx as nx
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, ".."))

K = 4
DENSITY = 0.25
INVARIANTS = ("TRANS", "LAM2")
COUNT = 40
RET_MIN, NET_MIN = 0.50, 0.05
Z95 = 1.959963984540054
F_CEIL = 0.35
NS_NEW = (44, 48)
BETA_LO, BETA_HI, R2_MIN, MIN_USABLE = 0.70, 1.30, 0.50, 8
NEAR_CEIL_K = 2          # k* 距网格上界 ≤2 视为"逼近上界"，用于评估 0.35n 放宽带来的偏置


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
        return {"n": n, "invariant": name, "source": "C-14", "error": "样本不足",
                "got": len(graphs)}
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
    kmax = max(ks_tested) if ks_tested else 0
    return {"n": n, "invariant": name, "source": "C-14", "effective_K": eff_k,
            "k_star": kstar, "f_star": (round(kstar / n, 4) if kstar else None),
            "k_max_tested": kmax, "ks_pass": ks_pass,
            "at_grid_ceiling": bool(kstar is not None and kstar >= kmax),
            "near_ceiling": bool(kstar is not None and (kmax - kstar) <= NEAR_CEIL_K)}


def pooled():
    """读已封存实验的格子，不重算。

    修正记录：本函数初版把 C-12 的 `ns_reference_only`（n=12/16/20）**也**读了进来，
    并且 n=24/28/32 在 C-12 与 C-13 里各出现一次被重复计入 → 实际 16 格且含重复，
    **违反封存 METHOD §2 规定的 14 格**。首次运行得到的 β=1.806/R²=0.882 是那个错误样本的产物，
    已作废（修正在 reveal 之前完成，且如实记录在 RESULTS 与提交信息里）。
    """
    want = {24, 28, 32, 36, 40}
    seen = {}
    for label, rel in (("C-12", os.path.join(EXP, "C12_规模收敛性", "RESULTS.json")),
                       ("C-13", os.path.join(EXP, "C13_标度律", "RESULTS.json"))):
        d = json.load(open(rel, encoding="utf-8"))
        for c in d["cells"]:
            if c["n"] not in want:
                continue
            # C-12 存 curve（逐点列表），C-13 存 ks_pass/ks_tested（整数列表），两种都要吃。
            # 上一版只认 curve，把 C-13 的六个格子整批过滤掉了——靠 main 里的样本数断言才暴露。
            if "curve" in c:
                kp = [p["k"] for p in c["curve"] if p["pass"]]
                kt = [p["k"] for p in c["curve"]]
            else:
                kp = list(c.get("ks_pass") or [])
                kt = list(c.get("ks_tested") or [])
            if not kt:
                continue
            key = (c["n"], c["invariant"])
            if key in seen:          # 同一格两处都有记录时只保留第一次，绝不重复计入回归
                continue
            kstar = max(kp) if kp else None
            seen[key] = {"n": c["n"], "invariant": c["invariant"], "source": label,
                         "effective_K": c.get("effective_K"), "k_star": kstar,
                         "f_star": (round(kstar / c["n"], 4) if kstar else None),
                         "k_max_tested": max(kt) if kt else 0,
                         "at_grid_ceiling": bool(kstar and kstar >= max(kt)),
                         "near_ceiling": bool(kstar and (max(kt) - kstar) <= NEAR_CEIL_K)}
    return list(seen.values())


def ols(pairs):
    n = len(pairs)
    sx = sum(p[0] for p in pairs); sy = sum(p[1] for p in pairs)
    sxx = sum(p[0] ** 2 for p in pairs); sxy = sum(p[0] * p[1] for p in pairs)
    den = n * sxx - sx * sx
    if den == 0:
        return None, None
    b = (n * sxy - sx * sy) / den
    a = (sy - b * sx) / n
    ybar = sy / n
    ss_tot = sum((p[1] - ybar) ** 2 for p in pairs)
    ss_res = sum((p[1] - (a + b * p[0])) ** 2 for p in pairs)
    return b, (1 - ss_res / ss_tot if ss_tot else None)


def main():
    old = pooled()
    new = [new_cell(n, iv) for n in NS_NEW for iv in INVARIANTS]
    cells = old + new
    # 封存 METHOD §2 规定样本恰为 7 个 n × 2 个不变量 = 14 格。
    # 数量一不对就说明样本偏离口径，直接拒绝出结果，而不是拿错的格子数去回归。
    if len(cells) != 14:
        raise SystemExit("样本数 %d ≠ 封口的 14 格，拒绝裁决" % len(cells))
    ns = sorted({c["n"] for c in cells})
    if ns != [24, 28, 32, 36, 40, 44, 48]:
        raise SystemExit("n 集合 %s 与封存口径不符，拒绝裁决" % ns)
    usable = [c for c in cells if c.get("k_star") and not c.get("at_grid_ceiling")]
    print("   格子 = %d（C-12/C-13 共 %d + 新增 %d）｜ 可用 %d"
          % (len(cells), len(old), len(new), len(usable)))
    for c in cells:
        tag = "参与" if c in usable else ("顶界剔除" if c.get("at_grid_ceiling") else "无过线剔除")
        print("      n=%-3d %-5s k*=%-5s f*=%-7s kmax=%-3d %s%s"
              % (c["n"], c["invariant"], str(c.get("k_star")), str(c.get("f_star")),
                 c.get("k_max_tested", 0), tag,
                 "  ← 逼近上界" if c.get("near_ceiling") and c in usable else ""))

    if len(usable) < MIN_USABLE:
        b = r2 = None
        verdict, why = "NOT_ADJUDICABLE", "可用格 %d < %d" % (len(usable), MIN_USABLE)
    else:
        b, r2 = ols([(math.log(c["n"]), math.log(c["k_star"])) for c in usable])
        in_band = BETA_LO <= b <= BETA_HI
        good_fit = r2 >= R2_MIN
        verdict = "supported" if (in_band and good_fit) else "not_supported"
        why = "beta=%.4f 落在 [%.2f, %.2f]? %s ｜ R2=%.4f >= %.2f? %s" % (
            b, BETA_LO, BETA_HI, in_band, r2, R2_MIN, good_fit)
    near = [c for c in usable if c.get("near_ceiling")]
    print("\n   β = %s ｜ R² = %s ｜ 两侧带 [%.2f, %.2f] 且 R²>=%.2f"
          % (None if b is None else round(b, 4), None if r2 is None else round(r2, 4),
             BETA_LO, BETA_HI, R2_MIN))
    print("   裁决 = %s （%s）" % (verdict, why))
    print("   逼近上界的可用格 = %d/%d（用于评估 0.35n 网格放宽对 β 的机械抬升）"
          % (len(near), len(usable)))

    out = {"experiment": "C-14", "protocol": "METHOD.md (PREREGISTERED before run)",
           "sealed_claim": "P-2026-12-26-07",
           "seal_anchor": "github:YIMENGLAOSHI/heng:bdf981641221a7a9fada5c2ad3cea755875d16b7:ledger/blind.jsonl",
           "criteria": {"beta_band": [BETA_LO, BETA_HI], "r2_min": R2_MIN,
                        "min_usable": MIN_USABLE, "twosided": True},
           "density": DENSITY, "K": K, "ns_new": list(NS_NEW),
           "cells": cells,
           "usable": [{"n": c["n"], "invariant": c["invariant"], "source": c["source"],
                       "k_star": c["k_star"], "f_star": c["f_star"],
                       "near_ceiling": bool(c.get("near_ceiling"))} for c in usable],
           "near_ceiling_usable": len(near),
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
