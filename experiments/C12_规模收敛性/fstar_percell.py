#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fstar_percell.py — C-12 逐格 f*(K) 的规模收敛性（口径见同目录 METHOD.md）。

与 C-11 的唯一区别是**聚合方式**：不再跨 (density, invariant) 取 max，
而是每格单独给 f*，再看跨 n 是否收敛。C-11 的 max 聚合会藏掉整条失败的组合
（n=20 的 d=0.15/LAM2 一个格都没过线，聚合值却照样报 0.2），那正是本轮要修的偏差。

执行纪律：METHOD.md 写完并封存预言指纹**之后**才运行本脚本。
"""
from __future__ import annotations
import json
import math
import os
import sys

import networkx as nx
import numpy as np

K = 4
NS_NEW = (24, 28, 32)          # 只有这些 n 进裁决
NS_REF = (12, 16, 20)          # 旧数据，只作对照
DENSITY = 0.25                 # 见 METHOD.md §4：这个选择偏向"收敛"，故已声明
INVARIANTS = ("TRANS", "LAM2")
COUNT = 40
RET_MIN = 0.50
NET_MIN = 0.05
Z95 = 1.959963984540054
F_CEIL = 0.35                  # 网格上界：f*/n 到顶的格不参与极差
RANGE_PRED = 0.125             # 预测极差 > 0.125


def geom_family(n, density, seed0, count):
    out = []
    rs = np.linspace(0.25, 1.2, 20)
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
    if name == "TRANS":
        return float(nx.transitivity(g))
    raise ValueError(name)


def balanced_labels(vals, k):
    v = np.asarray(vals, dtype=float)
    order = np.argsort(v, kind="stable")
    labels = np.empty(len(v), dtype=int)
    edges = np.linspace(0, len(v), k + 1).astype(int)
    for i in range(k):
        labels[order[edges[i]:edges[i + 1]]] = i
    return labels


def wilson_lower(hits, total, z=Z95):
    if total == 0:
        return 0.0
    p = hits / total
    d = 1 + z * z / total
    c = p + z * z / (2 * total)
    m = z * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total))
    return (c - m) / d


def one_cell(n, density, name):
    """一个 (n, density, invariant) 格：返回逐点曲线与该格的 f*。"""
    graphs = geom_family(n, density, seed0=1000 + n * 10, count=COUNT)
    if len(graphs) < COUNT // 2:
        return {"n": n, "density": density, "invariant": name,
                "error": "样本不足", "got": len(graphs)}
    vals = [inv(g, name) for g in graphs]
    labels = balanced_labels(vals, K)
    bounds = list(np.quantile(vals, np.linspace(0, 1, K + 1)[1:-1]))
    counts = np.bincount(labels, minlength=K)
    eff_k = int((counts > 0).sum())
    majority = float(counts.max()) / len(labels)
    curve = []
    passing = []
    for k in range(1, int(F_CEIL * n) + 1):
        hits = total = 0
        for i, g in enumerate(graphs):
            if g.number_of_nodes() <= k:
                continue
            q = g.copy()
            q.remove_nodes_from(list(q.nodes())[:k])
            if q.number_of_nodes() < 2:
                continue
            try:
                v = inv(q, name)
            except Exception:
                continue
            lab = int(np.searchsorted(bounds, v, side="right")) if bounds else 0
            lab = min(max(lab, 0), K - 1)
            hits += int(lab == int(labels[i]))
            total += 1
        f = round(k / n, 4)
        if total == 0:
            continue
        r = hits / total
        wl = wilson_lower(hits, total)
        ok = (eff_k == K and r >= RET_MIN and (r - majority) >= NET_MIN and wl > majority)
        curve.append({"f": f, "k": k, "preservation": round(r, 4), "total": total,
                      "majority_baseline": round(majority, 4),
                      "net_gain": round(r - majority, 4),
                      "wilson_lower": round(wl, 4), "pass": bool(ok)})
        if ok:
            passing.append(f)
    fstar = max(passing) if passing else None
    at_ceiling = bool(fstar is not None and fstar >= max(c["f"] for c in curve) - 1e-9)
    return {"n": n, "density": density, "invariant": name, "effective_K": eff_k,
            "curve": curve, "f_star_4": fstar, "at_grid_ceiling": at_ceiling,
            "in_range": bool(fstar is not None and not at_ceiling)}


def run():
    cells = []
    for n in list(NS_NEW) + list(NS_REF):
        for name in INVARIANTS:
            cells.append(one_cell(n, DENSITY, name))
    verdict_cells = [c for c in cells if c["n"] in NS_NEW]
    usable = [c for c in verdict_cells if c.get("in_range")]
    dead = [c for c in verdict_cells if c.get("f_star_4") is None]
    ceil = [c for c in verdict_cells if c.get("at_grid_ceiling")]
    return cells, usable, dead, ceil


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    cells, usable, dead, ceil = run()
    if usable:
        fs = [c["f_star_4"] for c in usable]
        rng = round(max(fs) - min(fs), 4)
    else:
        fs, rng = [], None
    if len(dead) >= 3:
        status = "NOT_ADJUDICABLE"
        why = "%d/%d 格整条无过线，样本不足以谈收敛" % (len(dead), len(usable) + len(dead) + len(ceil))
    elif rng is None:
        status = "NOT_ADJUDICABLE"
        why = "无任何格可用于极差计算（全部顶界或失败）"
    else:
        status = None
        why = "极差 %s 对比阈值 %s" % (rng, RANGE_PRED)

    out = {"experiment": "C-12", "protocol": "METHOD.md (PREREGISTERED before run)",
           "K": K, "density": DENSITY, "ns_adjudicated": list(NS_NEW),
           "ns_reference_only": list(NS_REF), "invariants": list(INVARIANTS),
           "criteria": {"effective_K_equals_K": True, "preservation_min": RET_MIN,
                        "net_gain_min": NET_MIN, "wilson_lower_gt_majority": True},
           "aggregation": "per-cell（不做跨组合取 max，见 METHOD.md §0 勘误）",
           "ceiling_rule": "顶到网格上界 0.35n 的格不参与极差计算",
           "cells": cells,
           "usable_cells": [{"n": c["n"], "invariant": c["invariant"],
                             "f_star_4": c["f_star_4"]} for c in usable],
           "excluded_dead_cells": [{"n": c["n"], "invariant": c["invariant"]} for c in dead],
           "excluded_ceiling_cells": [{"n": c["n"], "invariant": c["invariant"],
                                       "f_star_4": c["f_star_4"]} for c in ceil],
           "range_of_f_star": rng,
           "prediction": {"rule": "range > %.3f => supported" % RANGE_PRED,
                          "threshold": RANGE_PRED},
           "status_if_not_adjudicable": status, "reason": why}
    with open(os.path.join(here, "RESULTS.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)

    print("   进裁决的格（n ∈ %s, d=%s）:" % (list(NS_NEW), DENSITY))
    for c in cells:
        if c["n"] not in NS_NEW:
            continue
        tag = ("参与" if c.get("in_range") else
               "顶界剔除" if c.get("at_grid_ceiling") else
               "无过线剔除" if c.get("f_star_4") is None else "剔除")
        print("      n=%-3d %-5s f*=%-8s %s" % (c["n"], c["invariant"],
                                                 str(c.get("f_star_4")), tag))
    print("   可用格 f* = %s ｜ 极差 = %s ｜ 阈值 = %s" % (fs, rng, RANGE_PRED))
    print("   对照（旧 n，不进裁决）: %s"
          % [(c["n"], c["invariant"], c.get("f_star_4")) for c in cells if c["n"] in NS_REF])
    if status:
        print("   状态 = %s（%s）" % (status, why))
    else:
        print("   极差 %s %s %s → 待按封存口径裁决"
              % (rng, ">" if rng > RANGE_PRED else "<=", RANGE_PRED))
    return 0


if __name__ == "__main__":
    sys.exit(main())
