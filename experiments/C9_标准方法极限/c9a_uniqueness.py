# -*- coding: utf-8 -*-
"""C9a — 唯一性普查（文献标准方法 × 全部非同构图 n<=7）

问题：在完整 graph atlas（156@n=6, 1044@n=7）上，
  WL 哈希 / 拉普拉斯谱 / TDA 持续同调 / 融合指纹 各自能把图区分到什么程度？

方法出处（非独立探索）：
  - WL 哈希：Weisfeiler-Lehman 1968；Shervashidze et al. 2011 (WL subtree kernel)；
    networkx.weisfeiler_lehman_graph_hash 直接实现
  - 拉普拉斯谱：Fiedler 1973；Chung 1997 Spectral Graph Theory
  - 持续同调指纹：Edelsbrunner & Harer 2008；gudhi RipsComplex（最短路度量）
  - 融合：谱 + 度序列 + TDA 拼接（标准 early-fusion baseline）

预注册判定：
  - collision_rate == 0  -> SUPPORTED（唯一标识）
  - collision_rate <= 1% -> WEAK
  - collision_rate > 1%  -> REFUTED
输出 results_c9a.json（机器可读）。
"""
import json
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, ".")
from atlas_lab import (atlas_graphs, by_n, degree_vector, laplacian_spectrum,
                       pad, ph_fingerprint, spectral_feature, wl_hash)


def collision_report(names, keys):
    total = len(keys)
    buckets = defaultdict(list)
    for i, k in enumerate(keys):
        buckets[k].append(i)
    dup = {k: v for k, v in buckets.items() if len(v) > 1}
    n_collided = sum(len(v) for v in dup.values())
    rate = n_collided / total if total else 0.0
    examples = []
    for k, idxs in list(dup.items())[:5]:
        examples.append([names[i] for i in idxs[:6]])
    return {
        "graphs": total,
        "distinct_keys": len(buckets),
        "graphs_in_collision": n_collided,
        "collision_rate": round(rate, 6),
        "verdict": ("SUPPORTED" if rate == 0 else
                    "WEAK" if rate <= 0.01 else "REFUTED"),
        "examples": examples,
    }


def main():
    graphs = atlas_graphs(n_min=4, n_max=7)
    grouped = by_n(graphs)
    report = {"dataset": "networkx graph_atlas n=4..7",
              "counts": {str(n): len(v) for n, v in sorted(grouped.items())},
              "methods": {}}

    names = ["n%d#%d" % (g.number_of_nodes(), i) for i, g in enumerate(graphs)]

    wl_keys = [wl_hash(g) for g in graphs]
    report["methods"]["WL_hash"] = collision_report(names, wl_keys)

    spec_keys = []
    for g in graphs:
        s = spectral_feature(g)
        spec_keys.append(tuple(np.round(s, 8)))
    report["methods"]["Laplacian_plus_degree"] = collision_report(names, spec_keys)

    ph_keys = []
    ph_vecs = []
    for g in graphs:
        v = ph_fingerprint(g)
        ph_vecs.append(v)
        ph_keys.append(tuple(np.round(v, 8)))
    report["methods"]["TDA_persistent_homology"] = collision_report(names, ph_keys)

    comb_keys = []
    for i, g in enumerate(graphs):
        s = spectral_feature(g)
        comb_keys.append(tuple(np.round(np.concatenate([s, ph_vecs[i]]), 8)))
    report["methods"]["Fused_spectral_TDA"] = collision_report(names, comb_keys)

    per_n = {}
    for n, gs in sorted(grouped.items()):
        w = [wl_hash(g) for g in gs]
        per_n[str(n)] = {
            "WL_distinct": len(set(w)),
            "WL_total": len(gs),
        }
    report["per_n_WL"] = per_n

    with open("results_c9a.json", "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)

    for name, r in report["methods"].items():
        print("%-24s graphs=%5d distinct=%5d collision=%6d rate=%.4f -> %s"
              % (name, r["graphs"], r["distinct_keys"],
                 r["graphs_in_collision"], r["collision_rate"], r["verdict"]))
    print("per-n WL:", report["per_n_WL"])


if __name__ == "__main__":
    main()
