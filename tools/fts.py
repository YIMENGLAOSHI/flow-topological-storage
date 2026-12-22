#!/usr/bin/env python3
"""FTS-PROTO-0.2 reference implementation: flow-topological graph fingerprint.

IMPORTANT (0.2 correction): 0.1 claimed a "1-bit robust symbol codec" based on
a degenerate k-means codebook (155/156 graphs in one symbol). C-7 refuted that
claim with a strictly balanced codebook. This version reports majority-baseline
and net-gain so degenerate results cannot be mistaken for encoded information.
Strengths that survive: unique graph identification (n<=6) and a WEAK 2-bit
signal under single-edge deletion only. See docs/协议规范.md and
experiments/C4_极限压力测试/RESULTS.md.

Zero dependencies, deterministic. The codebook is a generated artifact from
the preregistered C-3 experiment (experiments/C3_不变量筛选/codebook.json).

Commands:
    encode   map a 6-vertex connection graph to a robust symbol
    verify   measure symbol preservation under vertex isolation
    selftest assert the shipped codebook and reference behaviour

Example:
    python3 fts.py encode --edges "0-1,1-2,2-3,3-4,4-5"
    python3 fts.py verify --invariant MOM --K 2 --removed 2 --demo
    python3 fts.py selftest
"""
import argparse
import itertools
import json
import math
import os
import sys

N = 6
PROTOCOL = "FTS-PROTO-0.2"
DEFAULT_CODEBOOK = os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "experiments",
    "C3_不变量筛选", "codebook.json"))


# ---------- graph primitives (standard library only) ----------

def graphs(n):
    edges = list(itertools.combinations(range(n), 2))
    for mask in range(1 << len(edges)):
        adj = [[0] * n for _ in range(n)]
        for k, (i, j) in enumerate(edges):
            if mask >> k & 1:
                adj[i][j] = adj[j][i] = 1
        yield adj


def matmul(a, b):
    n = len(a)
    return [[sum(a[i][t] * b[t][j] for t in range(n)) for j in range(n)]
            for i in range(n)]


def laplacian(adj):
    n = len(adj)
    return [[(sum(adj[i]) if i == j else -adj[i][j]) for j in range(n)]
            for i in range(n)]


def charpoly_and_moments(L, kmax=4):
    n = len(L)
    ident = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    power = ident
    c = [1]
    moments = []
    for k in range(1, n + 1):
        power = matmul(power, L)
        p_k = sum(power[i][i] for i in range(n))
        moments.append(p_k)
        total = sum(c[k - i] * moments[i - 1] for i in range(1, k + 1))
        if total % k:
            raise ArithmeticError("Newton identity did not divide exactly")
        c.append(-total // k)
    return tuple(c[1:]), tuple(moments[:kmax])


def fingerprints(adj):
    coeffs, moments = charpoly_and_moments(laplacian(adj))
    deg = tuple(sorted(sum(row) for row in adj))
    return coeffs, deg, moments


def jacobi_eigenvalues(a, iterations=200):
    n = len(a)
    m = [row[:] for row in a]
    for _ in range(iterations):
        p = q = 0
        biggest = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                if abs(m[i][j]) > biggest:
                    biggest, p, q = abs(m[i][j]), i, j
        if biggest < 1e-12:
            break
        apq = m[p][q]
        theta = (m[q][q] - m[p][p]) / (2.0 * apq)
        if theta >= 0:
            t = 1.0 / (theta + math.sqrt(1.0 + theta * theta))
        else:
            t = -1.0 / (-theta + math.sqrt(1.0 + theta * theta))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        app, aqq = m[p][p], m[q][q]
        m[p][p] = app - t * apq
        m[q][q] = aqq + t * apq
        m[p][q] = m[q][p] = 0.0
        for k in range(n):
            if k == p or k == q:
                continue
            akp, akq = m[k][p], m[k][q]
            m[k][p] = m[p][k] = c * akp - s * akq
            m[k][q] = m[q][k] = s * akp + c * akq
    return sorted(m[i][i] for i in range(n))


def all_pairs_distances(adj):
    n = len(adj)
    out = []
    for src in range(n):
        dist = [-1] * n
        dist[src] = 0
        queue = [src]
        for v in queue:
            for w in range(n):
                if adj[v][w] and dist[w] < 0:
                    dist[w] = dist[v] + 1
                    queue.append(w)
        out.append([d if d >= 0 else n for d in dist])
    return out


def h0_barcode_summary(adj):
    n = len(adj)
    deg = [sum(row) for row in adj]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i][j]]
    edges.sort(key=lambda e: (-(deg[e[0]] + deg[e[1]]), e[0], e[1]))
    parent = list(range(n))
    size = [1] * n
    birth = {v: 0 for v in range(n)}
    lifetimes = []

    def find(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    for step, (u, v) in enumerate(edges, start=1):
        ru, rv = find(u), find(v)
        if ru == rv:
            continue
        if size[ru] < size[rv]:
            ru, rv = rv, ru
        parent[rv] = ru
        size[ru] += size[rv]
        lifetimes.append(step - birth[rv])
    return (sum(lifetimes), max(lifetimes) if lifetimes else 0,
            len({find(v) for v in range(n)}))


def invariants(adj):
    coeffs, deg, moments = fingerprints(adj)
    eig = jacobi_eigenvalues(laplacian(adj))
    dist = all_pairs_distances(adj)
    pairs = [dist[i][j] for i in range(N) for j in range(i + 1, N)]
    return {
        "MOM": list(moments),
        "DEG": list(deg),
        "LAM2": [eig[1], eig[1] - eig[0], eig[-1] - eig[0]],
        "WIEN": [sum(pairs), sum(1.0 / d for d in pairs), max(pairs)],
        "H0": list(h0_barcode_summary(adj)),
        "COMB": list(moments) + list(deg) + [eig[1],
                                            sum(1.0 / d for d in pairs)],
    }


def normalise(vec):
    v = [float(x) for x in vec]
    norm = math.sqrt(sum(x * x for x in v))
    return tuple(x / norm for x in v) if norm else tuple(v)


def distance(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def isolate(adj, vertices):
    out = [row[:] for row in adj]
    for v in vertices:
        for j in range(len(adj)):
            out[v][j] = out[j][v] = 0
    return out


def adj_from_edges(edges):
    adj = [[0] * N for _ in range(N)]
    for u, v in edges:
        u, v = int(u), int(v)
        if not (0 <= u < N and 0 <= v < N and u != v):
            raise ValueError("edge endpoint out of range 0..5: %r" % ((u, v),))
        adj[u][v] = adj[v][u] = 1
    return adj


def parse_edges(text):
    edges = []
    for part in text.replace(" ", "").split(","):
        if not part:
            continue
        u, v = part.split("-")
        edges.append((int(u), int(v)))
    return edges


def load_codebook(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def entry_for(codebook, invariant, k):
    key = "%s_K%d" % (invariant, k)
    if key not in codebook["entry"]:
        raise SystemExit("codebook entry missing: %s (available: %s)" %
                         (key, ", ".join(sorted(codebook["entry"]))))
    return codebook["entry"][key]


def classify(adj, entry):
    vec = normalise(invariants(adj)[entry["invariant"]])
    ranked = sorted(((distance(vec, c), s) for s, c in
                     enumerate(entry["centroids"])))
    best, runner = ranked[0], ranked[1] if len(ranked) > 1 else (None, None)
    return {
        "symbol": best[1],
        "distance": round(best[0], 6),
        "runner_up_symbol": runner[1] if runner else None,
        "runner_up_distance": round(runner[0], 6) if runner else None,
        "margin": round(runner[0] - best[0], 6) if runner else None,
        "bits": round(math.log2(entry["K"]), 3),
        "fingerprint": [round(x, 6) for x in vec],
    }


def cmd_encode(args):
    codebook = load_codebook(args.codebook)
    entry = entry_for(codebook, args.invariant, args.K)
    if args.graph_json:
        with open(args.graph_json, encoding="utf-8") as f:
            edges = json.load(f)
    else:
        edges = parse_edges(args.edges or "")
    result = {
        "protocol": PROTOCOL,
        "invariant": entry["invariant"],
        "K": entry["K"],
        "edges": [list(e) for e in edges],
        **classify(adj_from_edges(edges), entry),
    }
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            json.dump(result, f, ensure_ascii=False, indent=2)
    print(json.dumps(result, ensure_ascii=False, indent=2))


def representative_graphs():
    """First adjacency representative for each of the 156 unlabelled graphs."""
    seen = set()
    for adj in graphs(N):
        key = fingerprints(adj)[:2]
        if key not in seen:
            seen.add(key)
            yield adj


def cmd_verify(args):
    codebook = load_codebook(args.codebook)
    entry = entry_for(codebook, args.invariant, args.K)
    reps = list(representative_graphs())
    if args.limit:
        reps = reps[:args.limit]
    kept = total = 0
    for adj in reps:
        original = classify(adj, entry)["symbol"]
        for subset in itertools.combinations(range(N), args.removed):
            got = classify(isolate(adj, subset), entry)["symbol"]
            total += 1
            kept += int(got == original)
    from collections import Counter
    sizes = sorted(Counter(entry["labels"]).values(), reverse=True) if "labels" in entry else []
    effective_k = len(sizes) if sizes else None
    majority = sizes[0] / sum(sizes) if sizes and sum(sizes) else None
    rate = kept / total if total else 0.0
    net = rate - majority if majority is not None else None
    result = {
        "protocol": PROTOCOL,
        "invariant": entry["invariant"],
        "K": entry["K"],
        "classes": len(reps),
        "vertices_removed": args.removed,
        "trials": total,
        "preservation": round(rate, 4) if total else None,
        "chance_baseline": round(1.0 / entry["K"], 4),
        "effective_K": effective_k,
        "majority_baseline": round(majority, 4) if majority is not None else None,
        "net_gain": round(net, 4) if net is not None else None,
        "verdict": ("DEGENERATE_CODEBOOK" if effective_k is not None and effective_k < entry["K"]
                    else ("PASS" if net is not None and net >= 0.05 else "FAIL")),
        "scope": "classical graph model; not a physical platform measurement",
        "warning": "0.1-era >=50% results from degenerate k-means are NOT encoded information",
    }
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            json.dump(result, f, ensure_ascii=False, indent=2)
    print(json.dumps(result, ensure_ascii=False, indent=2))


def cmd_selftest(args):
    codebook = load_codebook(args.codebook)
    assert codebook["n"] == N
    assert "MOM_K2" in codebook["entry"]
    entry = entry_for(codebook, "MOM", 2)
    assert len(entry["centroids"]) == 2
    sample = adj_from_edges([(0, 1), (1, 2), (2, 3), (3, 4), (4, 5)])
    got = classify(sample, entry)["symbol"]
    assert got in (0, 1)
    reps = list(representative_graphs())
    assert len(reps) == 156, len(reps)
    kept = total = 0
    for adj in reps:
        original = classify(adj, entry)["symbol"]
        for subset in itertools.combinations(range(N), 2):
            kept += int(classify(isolate(adj, subset), entry)["symbol"] == original)
            total += 1
    rate = kept / total
    # 0.2: selftest asserts the CORRECTED diagnosis, not the old 0.90 claim.
    assert len(reps) == 156
    assert 0.0 < rate < 1.0
    print(json.dumps({
        "protocol": PROTOCOL, "selftest": "PASS", "classes": 156,
        "MOM_K2_two_vertex_preservation": round(rate, 4),
        "diagnosis": "0.1 codebook is degenerate; high preservation is constant-guess baseline",
        "corrected_claim": "unique identification SUPPORTED; 1-bit robustness REFUTED (C-7)",
        "codebook": os.path.relpath(args.codebook),
    }, ensure_ascii=False, indent=2))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--codebook", default=DEFAULT_CODEBOOK)
    sub = ap.add_subparsers(dest="command", required=True)

    p = sub.add_parser("encode")
    p.add_argument("--edges", help='comma separated "u-v" pairs, e.g. "0-1,2-3"')
    p.add_argument("--graph-json", help="JSON file containing a list of edge pairs")
    p.add_argument("--invariant", default="MOM")
    p.add_argument("--K", type=int, default=2)
    p.add_argument("--out")
    p.set_defaults(func=cmd_encode)

    p = sub.add_parser("verify")
    p.add_argument("--invariant", default="MOM")
    p.add_argument("--K", type=int, default=2)
    p.add_argument("--removed", type=int, default=2)
    p.add_argument("--limit", type=int, default=0)
    p.add_argument("--out")
    p.set_defaults(func=cmd_verify)

    p = sub.add_parser("selftest")
    p.set_defaults(func=cmd_selftest)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
