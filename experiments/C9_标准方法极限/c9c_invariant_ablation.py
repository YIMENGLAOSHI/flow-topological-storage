# -*- coding: utf-8 -*-
"""C9c — 标量不变量对照消融（文献标准不变量 × 全部删除枚举）

背景：C-7/C-8 用 MOM（谱矩均值）平衡码本测出 1 比特抗顶点丢失仅 0.3152，
C-006 据此宣称「1 比特天花板」。本实验用文献标准不变量重测同一问题，
判定「天花板」是本质限制还是不变量选择不当。

不变量（全部为教科书/文献标准量）：
  FIEDLER  λ2(L) 代数连通性 —— Fiedler 1973
  SPECTRAL_RADIUS  λmax(L) —— Chung 1997
  MEAN_DEGREE   2m/n
  MOM           tr(L)/n（C-7 同款，作对照）
  EDGES         m
  DIAMETER      图直径（最短路）
  TRANSITIVITY  三角形闭合率 —— Watts-Strogatz 1998

扰动（全部穷举）：删 1 顶点 / 删 2 顶点 / 删 1 边 / 删 2 边
数据：graph_atlas n=6（156）与 n=7（1043）分开报告。

预注册判定（沿用 C-3/C-7 阈值，一字不改）：
  每符号严格等容量（秩分位）；保持率 >= 0.50 且净增益 >= 0.05 且 CI 下界 > 多数基线
  -> SUPPORTED；否则 REFUTED。K=2 对应 1 bit，K=4 对应 2 bit。
输出 results_c9c.json。
"""
import json
import itertools
import sys

import networkx as nx
import numpy as np
from scipy.linalg import eigvalsh

sys.path.insert(0, ".")
from atlas_lab import (balanced_labels_1d, health, laplacian_spectrum,
                       score, wilson)

THRESHOLD = 0.50
NET_MIN = 0.05


def invariants(g):
    n = g.number_of_nodes()
    L = laplacian_spectrum(g)
    m = g.number_of_edges()
    degs = [d for _, d in g.degree()]
    try:
        diam = nx.diameter(g) if nx.is_connected(g) else float(n)
    except Exception:
        diam = float(n)
    tri = nx.transitivity(g)
    return {
        "FIEDLER": float(L[1]) if n > 1 else 0.0,
        "SPECTRAL_RADIUS": float(L[-1]) if n > 0 else 0.0,
        "MEAN_DEGREE": (2.0 * m / n) if n else 0.0,
        "MOM": float(L.mean()) if n else 0.0,
        "EDGES": float(m),
        "DIAMETER": float(diam),
        "TRANSITIVITY": float(tri),
    }


def perturb_sets(g):
    """Exhaustive deletions + C-7 comparable isolate model.

    del_v1/del_v2 : remove 1 / 2 vertices (physical atom-loss model)
    iso_v1/iso_v2 : keep vertex, drop all its edges (C-7 isolate() model)
    del_e1/del_e2 : remove 1 / 2 edges
    """
    out = {}
    ns = list(g.nodes())
    es = list(g.edges())
    out["del_v1"] = []
    for v in ns:
        h = g.copy(); h.remove_node(v)
        out["del_v1"].append(h)
    two_v = []
    for a, b in itertools.combinations(ns, 2):
        h = g.copy(); h.remove_nodes_from((a, b))
        two_v.append(h)
    out["del_v2"] = two_v
    out["iso_v1"] = []
    for v in ns:
        h = g.copy()
        for u in list(h.neighbors(v)):
            h.remove_edge(v, u)
        out["iso_v1"].append(h)
    two_iso = []
    for a, b in itertools.combinations(ns, 2):
        h = g.copy()
        for w in (a, b):
            for u in list(h.neighbors(w)):
                h.remove_edge(w, u)
        two_iso.append(h)
    out["iso_v2"] = two_iso
    one_e = []
    for e in es:
        h = g.copy(); h.remove_edge(*e)
        one_e.append(h)
    out["del_e1"] = one_e
    two_e = []
    for e1, e2 in itertools.combinations(es, 2):
        h = g.copy(); h.remove_edges_from((e1, e2))
        two_e.append(h)
    out["del_e2"] = two_e
    return out


def run_for_n(n_target, graphs):
    base = {k: [] for k in ("FIEDLER", "SPECTRAL_RADIUS", "MEAN_DEGREE",
                            "MOM", "EDGES", "DIAMETER", "TRANSITIVITY")}
    for g in graphs:
        inv = invariants(g)
        for k in base:
            base[k].append(inv[k])

    queries = {p: {k: [] for k in base} for p in
               ("del_v1", "del_v2", "iso_v1", "iso_v2", "del_e1", "del_e2")}
    truth = {p: [] for p in queries}
    for gi, g in enumerate(graphs):
        ps = perturb_sets(g)
        for p, hs in ps.items():
            for h in hs:
                if h.number_of_nodes() == 0:
                    continue
                inv = invariants(h)
                for k in base:
                    queries[p][k].append(inv[k])
                truth[p].append(gi)

    res = {}
    for k in base:
        bv = np.array(base[k])
        res[k] = {}
        for kk in (2, 4):
            lab = balanced_labels_1d(bv, kk)
            cents = np.array([bv[lab == c].mean() for c in range(kk)])
            entry = {"K": kk, "bits": round(np.log2(kk), 2),
                     "health": health(lab, kk)}
            for p in queries:
                qv = np.array(queries[p][k])
                pred = np.array([int(np.argmin(np.abs(cents - v))) for v in qv])
                tl = lab[np.array(truth[p])]
                s = score(tl, pred, kk)
                ok = (s["preservation"] >= THRESHOLD
                      and s["net_gain"] >= NET_MIN
                      and s["ci95"][0] > s["majority_baseline"])
                s["verdict"] = "SUPPORTED" if ok else "REFUTED"
                entry[p] = s
            res[k][str(kk)] = entry

    # headline: any K=4 (2-bit) breakthrough under each perturbation
    headline = {}
    for p in ("del_v1", "del_v2", "iso_v1", "iso_v2", "del_e1", "del_e2"):
        best_k4 = max(res[k]["4"][p]["preservation"] for k in base)
        best_name = max(base, key=lambda k: res[k]["4"][p]["preservation"])
        any_ok = any(res[k]["4"][p]["verdict"] == "SUPPORTED" for k in base)
        headline[p] = {"best_K4_preservation": round(best_k4, 4),
                       "best_invariant": best_name,
                       "any_supported": any_ok}
    for p in ("del_v1", "del_v2", "iso_v1", "iso_v2", "del_e1", "del_e2"):
        best_k2 = max(res[k]["2"][p]["preservation"] for k in base)
        headline[p]["best_K2_preservation"] = round(best_k2, 4)
    return res, headline


def main():
    from atlas_lab import atlas_graphs, by_n
    graphs = atlas_graphs(n_min=6, n_max=7, keep_edgeless=True)
    grouped = by_n(graphs)
    report = {"threshold": THRESHOLD, "net_min": NET_MIN,
              "codebook": "rank-quantile strictly balanced",
              "per_n": {}}
    for n in (6, 7):
        gs = grouped.get(n, [])
        if not gs:
            continue
        res, headline = run_for_n(n, gs)
        report["per_n"][str(n)] = {"graphs": len(gs),
                                   "invariants": res,
                                   "headline": headline}
        print("=== n=%d (%d graphs) ===" % (n, len(gs)))
        for p, h in headline.items():
            print("  %-8s K2_best=%.4f  K4_best=%.4f (%s)  any2bit=%s"
                  % (p, h["best_K2_preservation"], h["best_K4_preservation"],
                     h["best_invariant"], h["any_supported"]))
        for k in ("FIEDLER", "MOM"):
            e = res[k]["2"]
            print("  [%s K2] v1=%.4f(%s) v2=%.4f iso1=%.4f iso2=%.4f e1=%.4f e2=%.4f"
                  % (k, e["del_v1"]["preservation"], e["del_v1"]["verdict"],
                     e["del_v2"]["preservation"], e["iso_v1"]["preservation"],
                     e["iso_v2"]["preservation"], e["del_e1"]["preservation"],
                     e["del_e2"]["preservation"]))

    with open("results_c9c.json", "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)
    print("written results_c9c.json")


if __name__ == "__main__":
    main()
