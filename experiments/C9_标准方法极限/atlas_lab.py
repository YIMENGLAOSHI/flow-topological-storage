# -*- coding: utf-8 -*-
"""C9 shared lab utilities — literature-standard methods only.

Data source : networkx graph_atlas (all non-isomorphic graphs n<=7, 1044@n=7)
Hashing     : networkx.weisfeiler_lehman_graph_hash (Shervashidze 2011 WL subtree kernel family)
Spectrum    : scipy.linalg.eigh on Laplacian / normalized Laplacian
Persistence : gudhi RipsComplex on shortest-path metric (Edelsbrunner-Harer TDA)
Clustering  : sklearn KMeans(k-means++, n_init=20) + silhouette
Statistics  : Wilson CI, majority baseline, net gain, effective_K (mandatory health fields)

Deterministic: no RNG except sklearn KMeans with fixed random_state.
"""
import math
from collections import Counter

import gudhi
import networkx as nx
import numpy as np
from scipy.linalg import eigvalsh
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score

SEED = 20261222

# ---------------------------------------------------------------- data


def atlas_graphs(n_max=7, n_min=5, keep_edgeless=False):
    """All non-isomorphic graphs from the NetworkX graph atlas (n<=7)."""
    out = []
    for g in nx.graph_atlas_g():
        n = g.number_of_nodes()
        if n_min <= n <= n_max and (keep_edgeless or g.number_of_edges() > 0):
            out.append(nx.convert_node_labels_to_integers(g))
    return out


def by_n(graphs):
    d = {}
    for g in graphs:
        d.setdefault(g.number_of_nodes(), []).append(g)
    return d


# ---------------------------------------------------------------- perturbations


def drop_vertex(g, v):
    h = g.copy()
    h.remove_node(v)
    return nx.convert_node_labels_to_integers(h)


def drop_edge(g, e):
    h = g.copy()
    h.remove_edge(*e)
    return h


def all_vertex_deletions(g):
    return [drop_vertex(g, v) for v in g.nodes()]


def all_edge_deletions(g):
    return [drop_edge(g, e) for e in g.edges()]


def sample_deletions(g, per_type, seed=SEED):
    """Deterministic subset when exhaustive is too large."""
    rng = np.random.default_rng(seed + g.number_of_nodes() * 1009 + g.number_of_edges())
    vs = list(g.nodes())
    es = list(g.edges())
    take_v = min(per_type, len(vs))
    take_e = min(per_type, len(es))
    vi = rng.choice(len(vs), size=take_v, replace=False) if take_v else []
    ei = rng.choice(len(es), size=take_e, replace=False) if take_e else []
    return ([drop_vertex(g, vs[i]) for i in vi],
            [drop_edge(g, es[i]) for i in ei])


# ---------------------------------------------------------------- features


def wl_hash(g, iterations=3):
    return nx.weisfeiler_lehman_graph_hash(g, iterations=iterations, digest_size=16)


def laplacian_spectrum(g):
    """Sorted eigenvalues of combinatorial Laplacian (scipy, dense)."""
    n = g.number_of_nodes()
    if n == 0:
        return np.zeros(0)
    L = nx.laplacian_matrix(g).toarray().astype(float)
    return np.sort(eigvalsh(L))


def nlaplacian_spectrum(g):
    n = g.number_of_nodes()
    if n == 0:
        return np.zeros(0)
    L = nx.normalized_laplacian_matrix(g).toarray().astype(float)
    return np.sort(eigvalsh(L))


def degree_vector(g):
    return np.array(sorted(d for _, d in g.degree()), dtype=float)


def pad(spec, width):
    if len(spec) >= width:
        return spec[:width]
    out = np.full(width, 0.0)
    out[: len(spec)] = spec
    return out


def spectral_feature(g, width=7):
    """Standard spectral fingerprint: Laplacian spectrum + degree sequence."""
    return np.concatenate([pad(laplacian_spectrum(g), width),
                           pad(degree_vector(g), width)])


# ---------------------------------------------------------------- TDA fingerprint


def ph_fingerprint(g, hom_dim=1):
    """Persistent-homology fingerprint: VR on shortest-path metric (gudhi).

    Returns fixed-length vector: for each dim in {0,1}, sorted (death-birth)
    persistence of finite bars + count. Infinite H0 bar (whole component)
    excluded. Shortest-path inf -> large finite (disconnected), noted in docs.
    """
    n = g.number_of_nodes()
    if n <= 1:
        return np.zeros(4)
    try:
        dist = nx.floyd_warshall_numpy(g)
    except Exception:
        return np.zeros(4)
    dist = np.asarray(dist, dtype=float)
    big = 2.0 * n + 3.0
    dist[~np.isfinite(dist)] = big
    np.fill_diagonal(dist, 0.0)
    rc = gudhi.RipsComplex(distance_matrix=dist, max_edge_length=big)
    st = rc.create_simplex_tree(max_dimension=hom_dim + 1)
    st.persistence()
    feats = []
    for dim in (0, hom_dim):
        pers = []
        for b, d in st.persistence_intervals_in_dimension(dim):
            if np.isinf(d):
                continue
            pers.append(float(d - b))
        pers.sort(reverse=True)
        top = pers[:4] + [0.0] * (4 - len(pers))
        feats.extend(top)
        feats.append(float(len(pers)))
    return np.array(feats, dtype=float)


# ---------------------------------------------------------------- clustering


def balanced_labels_1d(values, k):
    """Strictly balanced codebook: rank + quantile split (every symbol equal size)."""
    order = np.argsort(values, kind="stable")
    labels = np.empty(len(values), dtype=int)
    for rank, idx in enumerate(order):
        labels[idx] = min(k - 1, rank * k // max(1, len(values)))
    return labels


def kmeans_labels(X, k, seed=SEED):
    km = KMeans(n_clusters=k, n_init=20, random_state=seed)
    return km.fit_predict(X), km


def health(labels, k):
    """Mandatory codebook-health fields (research-os C-009 discipline)."""
    sizes = sorted(Counter(labels).values(), reverse=True)
    n = sum(sizes)
    eff_k = len(sizes)
    majority = sizes[0] / n if n else 0.0
    return {
        "effective_K": eff_k,
        "cluster_sizes": sizes,
        "majority_baseline": round(majority, 4),
        "balanced": eff_k == k and (sizes[0] - sizes[-1]) <= 1,
    }


def score(true_labels, pred_labels, k, ci=True):
    kept = sum(1 for a, b in zip(true_labels, pred_labels) if a == b)
    total = len(true_labels)
    p = kept / total if total else 0.0
    sizes = sorted(Counter(true_labels).values(), reverse=True)
    majority = sizes[0] / total if total else 0.0
    out = {
        "kept": kept, "total": total,
        "preservation": round(p, 4),
        "majority_baseline": round(majority, 4),
        "net_gain": round(p - majority, 4),
    }
    if ci and total:
        lo, hi = wilson(kept, total)
        out["ci95"] = [round(lo, 4), round(hi, 4)]
    return out


def wilson(k, n, z=1.96):
    if n == 0:
        return (0.0, 1.0)
    ph = k / n
    denom = 1 + z * z / n
    centre = ph + z * z / (2 * n)
    rad = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n))
    return ((centre - rad) / denom, (centre + rad) / denom)


def silhouette(X, labels):
    k = len(set(labels))
    if k < 2 or k >= len(X):
        return None
    try:
        return round(float(silhouette_score(X, labels)), 4)
    except Exception:
        return None
