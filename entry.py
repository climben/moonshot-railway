"""Moonshot entry: a railway that serves the people with as little track as possible.

    python entry.py city.json network.json

    1. Candidate track: Delaunay edges between neighbouring populated cells,
       each scored by how many people live within 1 km of it.
    2. Grow the network greedily, always adding the segment that covers the
       most uncovered people per km, so the track stays short.
    3. Attach every peak, keep the network connected, then close the loops a
       single break would strand, which also shortens trips between peaks.

Pure numpy/scipy, deterministic.
"""

import json
import os
import sys
import heapq

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, dijkstra
from scipy.spatial import Delaunay, cKDTree

COVER_R = 1.0        # km: a person is served if they live within this of track
TARGET = float(os.environ.get("MOON_TARGET", "0.66"))    # share of the population to serve
MAX_EDGE = float(os.environ.get("MOON_MAXEDGE", "8.0"))  # km: longest useful segment
PROTECT = float(os.environ.get("MOON_PROTECT", "0.015"))  # cut-off share we design for
NN_K = 8


def build_candidates(pts):
    npix = len(pts)
    edges = set()
    if npix >= 3:
        try:
            for s in Delaunay(pts).simplices:
                for a, b in ((s[0], s[1]), (s[1], s[2]), (s[0], s[2])):
                    edges.add((a, b) if a < b else (b, a))
        except Exception:
            pass
    kt = cKDTree(pts)
    k = min(NN_K + 1, npix)
    if k > 1:
        _, nn = kt.query(pts, k=k)
        for i in range(npix):
            for j in nn[i][1:]:
                edges.add((i, int(j)) if i < int(j) else (int(j), i))
    return sorted(edges)


def main():
    city = json.load(open(sys.argv[1]))
    out_path = sys.argv[2]
    people = np.asarray(city["people"], float)
    peaks = np.asarray(city["peaks"], float)
    P, pops = people[:, :2], people[:, 2]
    total = float(pops.sum())
    npeak = len(peaks)

    pts = np.vstack([peaks, P])
    npix = len(pts)
    tree = cKDTree(pts)

    # ---- candidate segments -------------------------------------------------
    raw = build_candidates(pts)
    cand = []
    for a, b in raw:
        L = float(np.linalg.norm(pts[a] - pts[b]))
        if L <= 1e-9:
            continue
        cand.append((a, b, L))
    cand.sort(key=lambda e: (e[0], e[1]))
    ncand = len(cand)
    cand_a = np.array([c[0] for c in cand], int)
    cand_b = np.array([c[1] for c in cand], int)
    cand_L = np.array([c[2] for c in cand], float)
    short = (cand_L <= MAX_EDGE) | (cand_a < npeak) | (cand_b < npeak)

    # people within 1 km of every segment
    ctree = cKDTree(P)
    lists = []
    for a, b, L in cand:
        p, q = pts[a], pts[b]
        idx = ctree.query_ball_point((p + q) / 2.0, L / 2.0 + COVER_R + 0.1)
        if not idx:
            lists.append(np.zeros(0, int))
            continue
        c = P[idx]
        ab = q - p
        l2 = float(ab @ ab)
        t = np.clip(((c - p) @ ab) / l2, 0.0, 1.0)
        proj = p + t[:, None] * ab
        d = np.linalg.norm(c - proj, axis=1)
        lists.append(np.asarray(idx, int)[d <= COVER_R])
    offs = np.zeros(ncand + 1, int)
    for i, c in enumerate(lists):
        offs[i + 1] = offs[i] + len(c)
    flat = np.concatenate(lists) if ncand else np.zeros(0, int)
    flatpops = pops[flat]

    have = {tuple(sorted((cand[i][0], cand[i][1]))) for i in range(ncand)}
    cnt = np.zeros(len(P), int)
    connected = np.zeros(npix, bool)
    taken = np.zeros(ncand, bool)
    chosen = []
    cov_pop = 0.0

    def add(i):
        nonlocal cov_pop
        a, b, L = cand[i]
        s, e = offs[i], offs[i + 1]
        idx = flat[s:e]
        new = cnt[idx] == 0
        cov_pop += float(pops[idx[new]].sum())
        cnt[idx] += 1
        connected[a] = connected[b] = True
        chosen.append(i)
        taken[i] = True

    # ---- greedy growth ------------------------------------------------------
    if ncand == 0:
        raise SystemExit("no candidate segments")
    live = cnt[flat] == 0
    gains = np.add.reduceat(np.where(live, flatpops, 0.0), offs[:-1]) if ncand else np.zeros(0)
    ok = gains > 0
    ratio = np.where(ok, gains / np.maximum(cand_L, 1e-9), -1.0)
    seed = int(np.argmax(ratio))
    add(seed)

    guard = 0
    while cov_pop < TARGET * total and guard < 50000:
        guard += 1
        live = cnt[flat] == 0
        gains = np.add.reduceat(np.where(live, flatpops, 0.0), offs[:-1]) if ncand else np.zeros(0)
        ok = (~taken) & (gains > 0) & short & (connected[cand_a] | connected[cand_b])
        if not ok.any():
            break
        ratio = np.where(ok, gains / np.maximum(cand_L, 1e-9), -1.0)
        add(int(np.argmax(ratio)))

    # ---- attach every peak --------------------------------------------------
    adj = {}
    for i, (a, b, L) in enumerate(cand):
        adj.setdefault(a, []).append((b, L, i))
        adj.setdefault(b, []).append((a, L, i))
    src = [v for v in range(npix) if connected[v]]
    dist = {v: 0.0 for v in src}
    prev = {}
    pq = [(0.0, v) for v in src]
    heapq.heapify(pq)
    while pq:
        d, v = heapq.heappop(pq)
        if d > dist.get(v, 1e18):
            continue
        for w, L, i in adj.get(v, ()):
            nd = d + L
            if nd < dist.get(w, 1e18):
                dist[w] = nd
                prev[w] = (v, i)
                heapq.heappush(pq, (nd, w))
    for v in range(npeak):
        if v in dist and connected[v]:
            continue
        cur = v
        while cur in prev:
            p, i = prev[cur]
            if not taken[i]:
                add(i)
            cur = p
        if not connected[v]:
            # this peak sits in another component: walk from it to the network
            dd = {v: 0.0}
            pv = {}
            q2 = [(0.0, v)]
            heapq.heapify(q2)
            hit = None
            while q2:
                d, w = heapq.heappop(q2)
                if d > dd.get(w, 1e18):
                    continue
                if w != v and connected[w]:
                    hit = w
                    break
                for z, L, i in adj.get(w, ()):
                    nd = d + L
                    if nd < dd.get(z, 1e18):
                        dd[z] = nd
                        pv[z] = (w, i)
                        heapq.heappush(q2, (nd, z))
            if hit is not None:
                cur = hit
                while cur != v:
                    p, i = pv[cur]
                    if not taken[i]:
                        add(i)
                    cur = p

    # ---- one connected network ---------------------------------------------
    def components():
        par = list(range(npix))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        for i in chosen:
            a, b = cand[i][0], cand[i][1]
            ra, rb = find(a), find(b)
            if ra != rb:
                par[ra] = rb
        return find

    find = components()
    roots = {}
    for i in chosen:
        r = find(cand[i][0])
        roots[r] = roots.get(r, 0.0) + cand[i][2]
    if roots:
        main_root = max(roots, key=lambda r: roots[r])
    else:
        main_root = 0
    for i in list(chosen):
        if find(cand[i][0]) == main_root:
            continue
        a, b = cand[i][0], cand[i][1]
        best = None
        for j, (x, y, L) in enumerate(cand):
            if taken[j]:
                continue
            if (find(x) == main_root) != (find(y) == main_root):
                if best is None or L < best[2]:
                    best = (x, y, L, j)
        if best is not None:
            add(best[3])
            find = components()
            roots = {}
            for q in chosen:
                r = find(cand[q][0])
                roots[r] = roots.get(r, 0.0) + cand[q][2]
            main_root = max(roots, key=lambda r: roots[r])

    # ---- close the loops ----------------------------------------------------
    # The greedy network is long and thin: trips between peaks take a detour and a
    # single break strands track.  Both are fixed by adding links that close loops.

    def graph_matrix():
        rows = [cand[i][0] for i in chosen] + [cand[i][1] for i in chosen]
        cols = [cand[i][1] for i in chosen] + [cand[i][0] for i in chosen]
        w = np.concatenate([cand_L[list(chosen)], cand_L[list(chosen)]]) if chosen else np.zeros(0)
        return coo_matrix((w, (rows, cols)), shape=(npix, npix)).tocsr()

    def dijkstra_from_peaks():
        A = graph_matrix()
        return dijkstra(A, directed=False, indices=list(range(npeak)))[:, :npeak]

    def straight():
        d = np.linalg.norm(peaks[:, None, :] - peaks[None, :, :], axis=2)
        np.fill_diagonal(d, 1e9)
        return d

    ST = straight()

    def add_link(a, b):
        """Add a straight link between two nodes if it is new."""
        key = (a, b) if a < b else (b, a)
        if key in have:
            return False
        L = float(np.linalg.norm(pts[a] - pts[b]))
        cand.append((key[0], key[1], L))
        lists.append(np.zeros(0, int))
        have.add(key)
        refresh()
        add(len(cand) - 1)
        return True

    def refresh():
        nonlocal cand_a, cand_b, cand_L, offs, flat, flatpops, lists, short, taken
        cand_a = np.array([c[0] for c in cand], int)
        cand_b = np.array([c[1] for c in cand], int)
        cand_L = np.array([c[2] for c in cand], float)
        short = (cand_L <= MAX_EDGE) | (cand_a < npeak) | (cand_b < npeak)
        offs = np.zeros(len(cand) + 1, int)
        for i, c in enumerate(lists):
            offs[i + 1] = offs[i] + len(c)
        flat = np.concatenate(lists) if lists else np.zeros(0, int)
        flatpops = pops[flat]
        newt = np.zeros(len(cand), bool)
        old = min(len(taken), len(newt))
        newt[:old] = taken[:old]
        taken = newt

    # (a) shortcuts between peaks: they shorten trips and make loops.
    #     Stop as soon as trips are direct enough: the real railway scores
    #     1.42 to 1.60, so 1.30 leaves a comfortable margin.
    DETOUR_MAX = float(os.environ.get("MOON_DETOUR", "1.25"))
    for _ in range(10):
        Dm = dijkstra_from_peaks()
        ratio = Dm / ST
        np.fill_diagonal(ratio, 0.0)
        if float(np.mean(ratio[np.isfinite(ratio)])) <= DETOUR_MAX:
            break
        best = []
        for i in range(npeak):
            for j in range(i + 1, npeak):
                r = ratio[i, j]
                if r < 1.10:
                    continue
                L = float(ST[i, j])
                if L <= 1e-6:
                    continue
                gain = (Dm[i, j] - L) / L
                if gain > 0.25:
                    best.append((gain, L, i, j))
        if not best:
            break
        best.sort(key=lambda x: (-x[0], x[1]))
        added = 0
        for gain, L, i, j in best[:5]:
            if add_link(i, j):
                added += 1
        if not added:
            break

    # (b) break the track that one cut would strand
    try:
        import networkx as nx
    except Exception:
        nx = None
    if nx is not None:
        for _ in range(12):
            G = nx.Graph()
            for i in chosen:
                a, b, L = cand[i]
                G.add_edge(a, b, km=L)
            if npeak and 0 in G:
                bridges = list(nx.bridges(G))
                if not bridges:
                    break
                comp = {}
                for k, c in enumerate(nx.connected_components(G)):
                    for u in c:
                        comp[u] = k
                # a bridge strands a peak when the two sides hold different peaks
                bad = []
                for u, v in bridges:
                    ku, kv = comp[u], comp[v]
                    pu = sum(1 for p in range(npeak) if comp.get(p) == ku)
                    pv = sum(1 for p in range(npeak) if comp.get(p) == kv)
                    if pu and pv:
                        bad.append((u, v))
                if not bad:
                    break
                km = sum(G[u][v]["km"] for u, v in bad)
                total = sum(d["km"] for _, _, d in G.edges(data=True))
                if km <= 0.02 * max(total, 1e-9):
                    break
                # cheapest link that crosses each bad bridge
                done = False
                for u, v in bad:
                    side_u = [x for x in comp if comp[x] == comp[u]]
                    side_v = [x for x in comp if comp[x] == comp[v]]
                    if len(side_u) > 400 or len(side_v) > 400:
                        continue
                    cu = cKDTree(pts[side_u])
                    cv = cKDTree(pts[side_v])
                    best = None
                    for x in side_u:
                        d, idx = cv.query(pts[x], k=min(6, len(side_v)))
                        for dd, t in zip(np.atleast_1d(d), np.atleast_1d(idx)):
                            t = int(t)
                            if best is None or dd < best[0]:
                                best = (float(dd), x, side_v[t])
                    if best and best[0] > 1e-6:
                        if add_link(best[1], best[2]):
                            done = True
                            break
                if not done:
                    break

    links = [(cand[i][0], cand[i][1]) for i in chosen]
    net = {
        "nodes": [[float(x), float(y)] for x, y in pts],
        "links": [[int(a), int(b)] for a, b in links],
        "peaks": [int(i) for i in range(npeak)],
    }
    json.dump(net, open(out_path, "w"))
    print("nodes %d links %d track_km %.1f served %.3f" % (len(pts), len(links), sum(cand[i][2] for i in chosen), cov_pop / total))


if __name__ == "__main__":
    main()
