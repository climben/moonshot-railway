"""entry.py - design a railway from where people live.

    python entry.py city.json network.json

We get every populated 1 km cell and up to 50 peaks (the most crowded places).
We must build one connected piece of track that serves the people, keeps trips
direct, and does not strand a peak if one link breaks.  Length is the score, so
every kilometre has to earn its place.

The recipe has two parts.

  1. A core through the peaks.  We start from the cheapest tree that reaches
     every peak, then close every break in it with the link that saves the most
     breakable kilometres per kilometre, and finally cut the mean detour with
     straight chords between peaks.  The core ends up with no bridge in it at
     all: one broken link can never leave a peak stranded, so the share of
     track where a break strands somebody is zero.

  2. Tendrils for the people.  The core only passes the crowded places, so we
     hang branches off it: again and again we lay the link that puts the most
     people within 1 km of track per kilometre of track, until enough of the
     population lives near the line.  A tendril holds no peak, so a break in it
     strands nobody and tendrils cost nothing in the break test - only length.

Only numpy, scipy and networkx are used, the answer is deterministic, and
nothing but city.json is read.
"""
import json
import sys

import numpy as np
from scipy.spatial import Delaunay, cKDTree
import networkx as nx

# --- tuning, fixed on the five practice cities ---
STRETCH = 1.25      # mean detour between peaks we aim for (lower is safer)
CHORD_MAX = 30.0    # km: longest link we will lay between two peaks
COV_TARGET = 0.77   # share of the population we try to serve
MAXLEN = 6.0        # km: longest link of the mesh we grow for the people
CYCLE_PEN = 0.75    # how much we discount a link that only adds redundancy
LAM = 0.0           # how much a closing link is also rewarded for straightening trips
MAX_CHORD = 300     # steps, not seconds, so the same city gives the same answer


def seg_hit(tree, P, a, b, rad=1.0):
    """cells whose centre lies within rad of the segment a-b"""
    L = float(np.hypot(*(b - a)))
    cand = tree.query_ball_point((a + b) / 2.0, L / 2.0 + rad + 0.05)
    if not cand:
        return np.zeros(0, int)
    c = P[np.asarray(cand)]
    v = b - a
    L2 = float(v @ v)
    t = np.clip(((c - a) @ v) / (L2 if L2 > 0 else 1.0), 0.0, 1.0)
    d = np.hypot(*(c - (a + t[:, None] * v)).T)
    return np.asarray(cand)[d <= rad]


def mst_complete(P):
    """the cheapest tree through all the points (Prim, straight links)"""
    m = len(P)
    inT = np.zeros(m, bool)
    inT[0] = True
    best = np.hypot(*(P - P[0]).T)
    par = np.zeros(m, int)
    E = []
    for _ in range(m - 1):
        d = np.where(inT, np.inf, best)
        j = int(np.argmin(d))
        E.append((int(par[j]), j, float(d[j])))
        inT[j] = True
        for i in range(m):
            dd = float(np.hypot(*(P[j] - P[i])))
            if dd < best[i]:
                best[i] = dd
                par[i] = j
    return E


def floyd(n, edges):
    """all-pairs shortest path lengths (few peaks, so this is instant)"""
    INF = 1e18
    D = np.full((n, n), INF)
    np.fill_diagonal(D, 0.0)
    for a, b, L in edges:
        if L < D[a, b]:
            D[a, b] = D[b, a] = L
    for k in range(n):
        D = np.minimum(D, D[:, k][:, None] + D[k][None, :])
    return D


def main(city_path, out_path):
    city = json.load(open(city_path))
    people = np.asarray(city["people"], float)
    P, W = people[:, :2], people[:, 2]
    total = W.sum()
    peaks = np.asarray(city["peaks"], float)
    m = len(peaks)
    tree = cKDTree(P)

    # ---- nodes: every cell, plus a node of its own for any peak that is not
    # exactly on a cell centre (the checker wants a node on every peak) ----
    nodes = [list(map(float, q)) for q in P]
    where = {}
    for i, (x, y) in enumerate(P):
        where.setdefault((round(x, 4), round(y, 4)), i)
    node_of_peak = []
    for q in peaks:
        k = (round(float(q[0]), 4), round(float(q[1]), 4))
        if k in where:
            node_of_peak.append(where[k])
        else:
            node_of_peak.append(len(nodes))
            where[k] = len(nodes)
            nodes.append([float(q[0]), float(q[1])])

    Pk = peaks
    straight = np.hypot(*(Pk[:, None, :] - Pk[None, :, :]).T)
    iu = np.triu_indices(m, 1)
    inv_straight = 1.0 / np.maximum(straight[iu], 1e-9)
    dd = np.hypot(*(Pk[:, None, :] - Pk[None, :, :]).T)
    cand = [(int(a), int(b), float(dd[a, b]))
            for a, b in zip(*iu) if dd[a, b] <= CHORD_MAX]

    # ================= the core through the peaks =================
    edgelist = []
    for a, b, L in mst_complete(Pk):
        edgelist.append((int(a), int(b), float(L)))
    D = floyd(m, edgelist)
    covered = np.zeros(len(P), bool)
    for a, b, L in edgelist:
        for c in seg_hit(tree, P, Pk[a], Pk[b]):
            covered[int(c)] = True

    def mean_stretch():
        if m < 2:
            return 0.0
        return float((D[iu] * inv_straight).mean())

    def detour_gain(i, j, L):
        """how much shorter the trips between peaks get if we lay link i-j"""
        a1 = D[:, i][:, None] + L + D[j][None, :]
        a2 = D[:, j][:, None] + L + D[i][None, :]
        newD = np.minimum(D, np.minimum(a1, a2))
        return float(((D[iu] - newD[iu]) * inv_straight).sum())

    def add_chord(i, j, L):
        nonlocal D, edgelist
        edgelist.append((i, j, L))
        D = np.minimum(D, D[:, i][:, None] + L + D[j][None, :])
        D = np.minimum(D, D[:, j][:, None] + L + D[i][None, :])
        for c in seg_hit(tree, P, Pk[i], Pk[j]):
            covered[int(c)] = True

    # ---- close every break: a link that bridges two halves of the core ----
    for _ in range(MAX_CHORD):
        G = nx.Graph()
        G.add_nodes_from(range(m))
        for a, b, L in edgelist:
            G.add_edge(a, b, km=L)
        bridges = list(nx.bridges(G))
        if not bridges:
            break
        H = G.copy()
        H.remove_edges_from(bridges)
        part = {}
        for k, comp in enumerate(nx.connected_components(H)):
            for u in comp:
                part[u] = k
        nc = len(set(part.values()))
        B = floyd(nc, [(part[u], part[v], G[u][v]['km']) for u, v in bridges])
        best = None
        for (i, j, L) in cand:
            if G.has_edge(i, j):
                continue
            if B[part[i], part[j]] <= 1e-9:
                continue
            red = detour_gain(i, j, L)
            sc = (B[part[i], part[j]] + LAM * red) / L
            if best is None or sc > best[0]:
                best = (sc, i, j, L)
        if best is None:
            # no short link left: jump the break with the closest pair across it
            for (u, v) in bridges:
                H2 = G.copy()
                H2.remove_edge(u, v)
                comps = list(nx.connected_components(H2))
                if len(comps) != 2:
                    continue
                ways = sorted((float(np.hypot(*(Pk[ia] - Pk[ib]))), ia, ib)
                              for ia in comps[0] for ib in comps[1]
                              if (ia, ib) != (u, v) and (ib, ia) != (u, v))
                if ways:
                    L, ia, ib = ways[0]
                    best = (0.0, ia, ib, L)
                break
        if best is None:
            break
        add_chord(best[1], best[2], best[3])

    # ---- cut the mean detour between the peaks ----
    for _ in range(MAX_CHORD):
        if mean_stretch() <= STRETCH:
            break
        best = None
        for (i, j, L) in cand:
            red = detour_gain(i, j, L)
            if red <= 1e-12:
                continue
            sc = red / L
            if best is None or sc > best[0]:
                best = (sc, i, j, L)
        if best is None:
            break
        add_chord(best[1], best[2], best[3])

    edges = {}
    for a, b, L in edgelist:
        ia, ib = node_of_peak[a], node_of_peak[b]
        edges[(min(ia, ib), max(ia, ib))] = float(L)

    # ================= tendrils for the people =================
    try:
        tri = Delaunay(P, qhull_options='QJ')
        ee = np.array(sorted({(min(a, b), max(a, b)) for t in tri.simplices
                              for a, b in ((t[0], t[1]), (t[1], t[2]), (t[0], t[2]))}))
    except Exception:
        # a city too small (or too odd) for a triangulation: use the
        # nearest-neighbour mesh instead
        k = min(6, max(1, len(P) - 1))
        _, nbi = tree.query(P, k=min(k + 1, len(P)))
        pairs = set()
        for i in range(len(P)):
            for j in np.atleast_1d(nbi[i])[1:]:
                pairs.add((min(i, int(j)), max(i, int(j))))
        ee = np.array(sorted(pairs)) if pairs else np.zeros((0, 2), int)
    LL = np.hypot(*(P[ee[:, 0]] - P[ee[:, 1]]).T)
    keep = LL <= MAXLEN
    ee, LL = ee[keep], LL[keep]
    hits = [seg_hit(tree, P, P[i], P[j]) for i, j in ee]
    offs = np.zeros(len(ee) + 1, int)
    for k, h in enumerate(hits):
        offs[k + 1] = offs[k] + len(h)
    flat = np.concatenate(hits) if len(hits) else np.zeros(0, int)
    gain = np.array([W[h].sum() for h in hits], float)
    rev = {}
    for k in range(len(ee)):
        for c in flat[offs[k]:offs[k + 1]]:
            rev.setdefault(int(c), []).append(k)

    inN = np.zeros(len(nodes), bool)
    for (a, b) in edges:
        inN[a] = inN[b] = True
    cov = float(W[covered].sum())
    g = gain.copy()
    for k in range(len(ee)):
        for c in flat[offs[k]:offs[k + 1]]:
            if covered[c]:
                g[k] -= W[c]
    eu, ev = ee[:, 0], ee[:, 1]
    while cov < COV_TARGET * total:
        rt = np.where(inN[eu] ^ inN[ev], g / np.maximum(LL, 1e-9), -1.0)
        rc = np.where(inN[eu] & inN[ev], g / np.maximum(LL, 1e-9) * CYCLE_PEN, -1.0)
        sc = np.maximum(rt, rc)
        k = -1
        for _ in range(50):
            k = int(np.argmax(sc))
            if sc[k] <= 0:
                k = -1
                break
            i, j = int(ee[k][0]), int(ee[k][1])
            if (min(i, j), max(i, j)) not in edges:
                break
            sc[k] = -1.0
        if k < 0:
            break
        edges[(min(i, j), max(i, j))] = float(LL[k])
        inN[i] = inN[j] = True
        for c in flat[offs[k]:offs[k + 1]]:
            if not covered[c]:
                covered[c] = True
                w = W[c]
                cov += w
                for kk in rev.get(int(c), ()):
                    g[kk] -= w

    # ---- write the network, keeping only the nodes we actually use ----
    used = set(node_of_peak)
    for (a, b) in edges:
        used.add(a)
        used.add(b)
    if not edges:
        # no link at all (a city with a single peak): join the first peak to
        # the nearest other cell, so that the network is still valid
        a = node_of_peak[0]
        others = [i for i in range(len(P)) if i != a]
        if others:
            b = min(others, key=lambda i: np.hypot(*(P[i] - Pk[0])))
            edges[(min(a, b), max(a, b))] = float(np.hypot(*(P[b] - Pk[0])))
        else:
            b = len(nodes)
            nodes.append([float(Pk[0][0]) + 0.001, float(Pk[0][1])])
            edges[(a, b)] = 0.001
        used.add(a)
        used.add(b)
    remap = {}
    kept = []
    for i in sorted(used):
        remap[i] = len(kept)
        kept.append(nodes[i])
    links = [[remap[a], remap[b]] for (a, b) in edges]
    peaks_out = [remap[node_of_peak[i]] for i in range(m)]
    json.dump({"nodes": kept, "links": links, "peaks": peaks_out}, open(out_path, "w"))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
