#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""C-10 n>=8 稀疏几何图族零硬件复核 —— 压缩适用域声明（决策备忘录 P1）。

问题：C-9c 相图（2bit@<=14% / 1bit@<=33%）在 n=7 atlas 上成立，
n>=8 随机图曾失败（C-4）。本实验改用**稀疏几何图（单位圆盘）**族，
检验相图是否在稀疏结构上延续，从而把适用域从 "n<=7 atlas" 压缩成
明确的结构条件。

预注册：
  - 族：单位圆盘随机几何图，n in {8,10,12}，目标边密度 0.15/0.25（稀疏）
  - 不变量：LAM2（主）、TRANS（备）
  - 码本：平衡分位 K=2/4
  - 扰动：isolate-1 / isolate-2
  - 有效格门禁：effective_K==K 且 net_gain>=0.05（C-009）
  - 延续判据：K=4@isolate-1 保持率 >=0.50 的格数 >= 2（n 与密度组合）
    -> 适用域可扩展；否则维持 n<=7 限定
"""
from __future__ import annotations

import json
import os
import sys

import networkx as nx
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "C9_标准方法极限"))
sys.path.insert(0, os.path.dirname(__file__))


def inv(g, name):
    if name == "LAM2":
        lap = nx.normalized_laplacian_matrix(g).toarray().astype(float)
        ev = np.linalg.eigvalsh(lap)
        return float(ev[1]) if ev.size >= 2 else 0.0
    if name == "TRANS":
        return float(nx.transitivity(g))
    raise ValueError(name)


def balanced_labels(vals, K):
    v = np.asarray(vals, dtype=float)
    order = np.argsort(v, kind="stable")
    labels = np.empty(len(v), dtype=int)
    edges = np.linspace(0, len(v), K + 1).astype(int)
    for k in range(K):
        labels[order[edges[k]:edges[k + 1]]] = k
    return labels


def geom_family(n, density, seed0, count):
    """单位圆盘几何图：期望边密度 ≈ density。"""
    out = []
    # 连接半径 r 与密度的关系：E[density] = P(dist<=r) ≈ (r^2)*pi/(2*sqrt(3)? ) 近似用网格搜索
    # 直接采样 r 在 (0, sqrt(2)] 并过滤目标密度。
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
            d = nx.density(g)
            if abs(d - density) <= 0.05 and nx.is_connected(g):
                out.append(g)
                made += 1
                break
    return out


def preservation_family(graphs, vals, labels, name, K):
    v = np.asarray(vals, dtype=float)
    bounds = list(np.quantile(v, np.linspace(0, 1, K + 1)[1:-1])) if K > 1 else []
    out = {}
    for loss_name, k in (("isolate_1", 1), ("isolate_2", 2)):
        hits = total = 0
        for i, g in enumerate(graphs):
            if g.number_of_nodes() <= k:
                continue
            q = g.copy()
            q.remove_nodes_from(list(q.nodes())[:k])
            if q.number_of_nodes() < 2:
                continue
            try:
                val = inv(q, name)
            except Exception:
                continue
            lab_q = int(np.searchsorted(bounds, val, side="right")) if bounds else 0
            lab_q = min(max(lab_q, 0), K - 1)
            hits += int(lab_q == int(labels[i]))
            total += 1
        out[loss_name] = {"preservation": hits / total if total else None,
                          "hits": hits, "total": total}
    return out


def main():
    rows = []
    cells = []
    for n in (8, 10, 12):
        for dens in (0.15, 0.25):
            graphs = geom_family(n, dens, seed0=1000 + n * 10, count=40)
            if len(graphs) < 10:
                rows.append({"n": n, "density": dens, "note": f"only {len(graphs)} graphs"})
                continue
            for name in ("LAM2", "TRANS"):
                vals = [inv(g, name) for g in graphs]
                for K in (2, 4):
                    labels = balanced_labels(vals, K)
                    counts = np.bincount(labels, minlength=K)
                    eff = int((counts > 0).sum())
                    maj = float(counts.max() / labels.size)
                    pres = preservation_family(graphs, vals, labels, name, K)
                    for loss_name, d in pres.items():
                        p = d["preservation"]
                        net = (p - maj) if p is not None else None
                        valid = (eff == K) and net is not None and net >= 0.05
                        cells.append({
                            "n": n, "density": dens, "invariant": name, "K": K,
                            "loss": loss_name, "n_graphs": len(graphs),
                            "preservation": p, "majority_baseline": maj,
                            "net_gain": net, "effective_K": eff, "valid": valid,
                        })

    ok = [c for c in cells
          if c["K"] == 4 and c["loss"] == "isolate_1" and c["valid"]
          and c["preservation"] is not None and c["preservation"] >= 0.50]
    verdict = "EXTENDED" if len(ok) >= 2 else "NARROWED_TO_N_LE_7"
    report = {
        "experiment": "C-10 sparse geometric n>=8",
        "preregistered": "decision-memo P1; thresholds frozen",
        "cells": cells,
        "cells_passing_2bit": len(ok),
        "applicability_domain_verdict": verdict,
        "statement": (
            "适用域 = n<=7 atlas 或 稀疏几何图族中 K=4@isolate-1>=0.5 的 (n,density)"
            if verdict == "EXTENDED" else
            "适用域压缩为 n<=7 非同构图 atlas；n>=8 稀疏几何不保证相图延续"
        ),
        "scope": "classical graph model; NOT a mathematical theorem; real platform EXTERNAL_NOT_RUN",
    }
    out = os.path.join(os.path.dirname(__file__), "RESULTS.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    print(f"OK cells={len(cells)} passing_2bit={len(ok)} -> {verdict}")
    for c in ok:
        print(f"  pass: n={c['n']} d={c['density']} {c['invariant']} p={c['preservation']:.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
