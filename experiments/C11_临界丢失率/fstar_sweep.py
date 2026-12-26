#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""fstar_sweep.py — C-11 临界丢失率 f*(K) 扫描（口径见同目录 METHOD.md）。

执行顺序纪律：METHOD.md 先写完并封存预言指纹，**然后**才跑本脚本。
本脚本不判成败，只出数；裁决在 heng 侧按封存陈述做。

与 C-10 的关系：图族、不变量、码本构造、样本量、种子公式全部沿用，
唯一新增是「按 f 网格扫描 + 有效簇/净增益/Wilson 三重合格判据」——
因为 C-4 抓过退化聚类把 0 比特伪装成突破，不能不带上那两条守卫就谈临界点。
"""
from __future__ import annotations
import itertools
import json
import math
import os
import sys

import networkx as nx
import numpy as np

K = 4
NS = (12, 16, 20)
DENSITIES = (0.15, 0.25)
COUNT = 40
INVARIANTS = ("TRANS", "LAM2")
RET_MIN = 0.50            # C-3/C-4/C-10 同一阈值
NET_MIN = 0.05            # 相对多数类基线的净增益下限
Z95 = 1.959963984540054   # Wilson 用


def geom_family(n, density, seed0, count):
    """单位圆盘几何图，期望边密度 ≈ density（沿用 C-10 实现，含其已知近似）。"""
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


def cell(graphs, vals, labels, name, k_removed):
    """一个 (n, density, invariant, k) 格的保持率与合格性。"""
    bounds = list(np.quantile(vals, np.linspace(0, 1, K + 1)[1:-1]))
    counts = np.bincount(labels, minlength=K)
    eff_k = int((counts > 0).sum())
    majority = float(counts.max()) / len(labels)
    hits = total = 0
    for i, g in enumerate(graphs):
        if g.number_of_nodes() <= k_removed:
            continue
        q = g.copy()
        q.remove_nodes_from(list(q.nodes())[:k_removed])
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
    r = hits / total if total else None
    wl = wilson_lower(hits, total) if total else 0.0
    ok = (eff_k == K and r is not None and r >= RET_MIN
          and (r - majority) >= NET_MIN and wl > majority)
    return {"invariant": name, "k_removed": k_removed,
            "f": round(k_removed / len(graphs[0]), 4) if graphs else None,
            "effective_K": eff_k, "majority_baseline": round(majority, 4),
            "preservation": (round(r, 4) if r is not None else None),
            "net_gain": (round(r - majority, 4) if r is not None else None),
            "wilson_lower": round(wl, 4), "total": total,
            "valid_clusters": eff_k == K, "pass": bool(ok)}


def run():
    per_n = {}
    for n in NS:
        rows = []
        for dens in DENSITIES:
            graphs = geom_family(n, dens, seed0=1000 + n * 10, count=COUNT)
            if len(graphs) < COUNT // 2:
                rows.append({"density": dens, "error": "样本不足",
                             "got": len(graphs)})
                continue
            for name in INVARIANTS:
                vals = [inv(g, name) for g in graphs]
                labels = balanced_labels(vals, K)
                for k in range(1, int(0.35 * n) + 1):
                    c = cell(graphs, vals, labels, name, k)
                    c["density"] = dens
                    rows.append(c)
        fs = {}
        for c in rows:
            if c.get("valid_clusters") and c.get("preservation") is not None:
                fs.setdefault(c["f"], []).append(c)
        # f*(4) = 该 n 下存在合格格的最大 f（定义见 METHOD.md §1）
        passing = sorted([f for f, cs in fs.items() if any(x["pass"] for x in cs)])
        per_n[n] = {
            "cells": rows,
            "f_star_4": (passing[-1] if passing else None),
            "passing_f_grid": passing,
            "tested_f_grid": sorted(fs),
            "n_valid_cells": sum(len(v) for v in fs.values()),
        }
    return per_n


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    per_n = run()
    out = {
        "experiment": "C-11",
        "protocol": "METHOD.md (PREREGISTERED before run)",
        "K": K, "ns": list(NS), "densities": list(DENSITIES),
        "criteria": {"effective_K_equals_K": True, "preservation_min": RET_MIN,
                     "net_gain_min": NET_MIN, "wilson_lower_gt_majority": True},
        "per_n": {str(n): {"f_star_4": v["f_star_4"],
                           "passing_f_grid": v["passing_f_grid"],
                           "tested_f_grid": v["tested_f_grid"],
                           "n_valid_cells": v["n_valid_cells"]}
                  for n, v in per_n.items()},
        "cells_by_n": {str(n): v["cells"] for n, v in per_n.items()},
        "adjudication_target": "n=20 only (highest f resolution); other n reported but not used for verdict",
        "interval_pred": [0.14, 0.29],
    }
    with open(os.path.join(here, "RESULTS.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    for n in NS:
        print("   n=%-3d f*(4)=%-8s 过格 f = %s / 测过 = %s"
              % (n, str(per_n[n]["f_star_4"]), per_n[n]["passing_f_grid"],
                 per_n[n]["tested_f_grid"]))
    f20 = per_n[20]["f_star_4"]
    if f20 is None:
        print("   裁决 = NOT_ADJUDICABLE（n=20 无任何合格格）")
    elif 0.14 < f20 < 0.29:
        print("   n=20 f*(4) = %s → 落在 (0.14, 0.29) 内" % f20)
    else:
        print("   n=20 f*(4) = %s → 不在 (0.14, 0.29) 内" % f20)
    return 0


if __name__ == "__main__":
    sys.exit(main())
