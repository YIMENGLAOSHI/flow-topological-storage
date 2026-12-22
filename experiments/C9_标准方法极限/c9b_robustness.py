# -*- coding: utf-8 -*-
"""C9b — 扰动下的识别（文献标准方法）

问题：删除 1 个顶点（≈30% 之前是 2/6）或 1 条边后，还能不能认出原图？

三种标准判据：
  1. WL 哈希精确匹配率（哈希是离散量，预期接近 0 —— 文献已知性质）
  2. 最近邻检索 top-1：谱+度 / TDA 特征空间里，扰动图是否以原图为最近邻
     （fingerprint retrieval 标准做法）
  3. 平衡符号解码 K=2/4：sklearn KMeans(k-means++, n_init=20) 建码本，
     最近质心解码；报告多数类基线与净增益（C-009 纪律强制字段）

数据：networkx graph_atlas n=5..7（1241 个非空非同构图）。
扰动：每个图枚举全部单顶点删除 / 单条边删除（穷举，非抽样）。
输出 results_c9b.json。
"""
import json
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, ".")
from atlas_lab import (all_edge_deletions, all_vertex_deletions, atlas_graphs,
                       balanced_labels_1d, health, ph_fingerprint, score,
                       spectral_feature, wilson, wl_hash)


def nn_retrieval(queries, query_truth, refs, ref_ids, metric="euclidean"):
    """Top-1 nearest-neighbour retrieval in feature space (chunked)."""
    Q = np.asarray(queries, dtype=float)
    R = np.asarray(refs, dtype=float)
    if Q.ndim == 1:
        Q = Q.reshape(1, -1)
    hits = 0
    total = len(query_truth)
    chunk = max(1, min(512, total))
    for s in range(0, total, chunk):
        q = Q[s:s + chunk]
        d2 = ((q[:, None, :] - R[None, :, :]) ** 2).sum(axis=2)
        pred = d2.argmin(axis=1)
        hits += sum(1 for i, p in enumerate(pred)
                    if ref_ids[p] == query_truth[s + i])
    lo, hi = wilson(hits, total)
    return {"hits": hits, "total": total,
            "top1": round(hits / total, 4) if total else None,
            "ci95": [round(lo, 4), round(hi, 4)],
            "chance": round(1.0 / len(set(ref_ids)), 4)}


def main():
    graphs = atlas_graphs(n_min=5, n_max=7)
    print("atlas graphs:", len(graphs))
    spec = [spectral_feature(g) for g in graphs]
    tda = [ph_fingerprint(g) for g in graphs]
    wls = [wl_hash(g) for g in graphs]

    # ---- perturbed sets (exhaustive deletions) ----
    q_spec, q_tda, q_truth, q_kind = [], [], [], []
    wl_match = {"vertex": [0, 0], "edge": [0, 0]}
    for idx, g in enumerate(graphs):
        for h in all_vertex_deletions(g):
            q_spec.append(spectral_feature(h))
            q_tda.append(ph_fingerprint(h))
            q_truth.append(idx)
            q_kind.append("vertex")
            wl_match["vertex"][0] += int(wl_hash(h) == wls[idx])
            wl_match["vertex"][1] += 1
        for h in all_edge_deletions(g):
            q_spec.append(spectral_feature(h))
            q_tda.append(ph_fingerprint(h))
            q_truth.append(idx)
            q_kind.append("edge")
            wl_match["edge"][0] += int(wl_hash(h) == wls[idx])
            wl_match["edge"][1] += 1
    print("queries:", len(q_truth))

    report = {"dataset": "graph_atlas n=5..7", "graphs": len(graphs),
              "queries": len(q_truth)}

    report["WL_exact_match"] = {
        kind: {"hits": v[0], "total": v[1],
               "rate": round(v[0] / v[1], 4) if v[1] else None,
               "ci95": [round(x, 4) for x in wilson(v[0], v[1])]}
        for kind, v in wl_match.items()}

    for name, feats in (("spectral_degree", q_spec), ("TDA_ph", q_tda)):
        refs = spec if name == "spectral_degree" else tda
        rep = nn_retrieval(feats, q_truth, refs, list(range(len(graphs))))
        report["retrieval_" + name] = rep
        for kind in ("vertex", "edge"):
            sel = [i for i, k in enumerate(q_kind) if k == kind]
            sub_q = [feats[i] for i in sel]
            sub_t = [q_truth[i] for i in sel]
            report["retrieval_%s_%s" % (name, kind)] = nn_retrieval(
                sub_q, sub_t, refs, list(range(len(graphs))))

    # ---- balanced symbol decoding ----
    # scalar score = second Laplacian eigenvalue (Fiedler) — literature standard
    fiedler = np.array([s[1] for s in spec])
    y = np.asarray(q_truth)
    fiedler_q = np.array([s[1] for s in q_spec])
    sym = {}
    for k in (2, 4):
        lab = balanced_labels_1d(fiedler, k)
        cents = np.array([fiedler[lab == c].mean() for c in range(k)])
        pred = np.array([int(np.argmin(np.abs(cents - v))) for v in fiedler_q])
        true_sym = lab[y]
        rep = score(true_sym, pred, k)
        rep["health_original"] = health(lab, k)
        sym["K%d" % k] = rep
        for kind in ("vertex", "edge"):
            sel = [i for i, kk in enumerate(q_kind) if kk == kind]
            rep2 = score(true_sym[sel], pred[sel], k)
            sym["K%d_%s" % (k, kind)] = rep2
    report["balanced_symbol_decode"] = sym

    with open("results_c9b.json", "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2)

    for key in ("WL_exact_match", "retrieval_spectral_degree",
                "retrieval_TDA_ph", "retrieval_spectral_degree_vertex",
                "retrieval_spectral_degree_edge", "retrieval_TDA_ph_vertex",
                "retrieval_TDA_ph_edge"):
        print(key, report[key])
    print("symbol:", json.dumps(sym, ensure_ascii=False))


if __name__ == "__main__":
    main()
