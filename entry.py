"""entry.py - design a railway from where people live.

    python entry.py city.json network.json

We are given every populated 1 km cell and up to 50 peaks (the most crowded places).
We must build one connected piece of track that serves the people, keeps trips
direct, and does not strand a peak if one link breaks.  Length is the score, so
every kilometre has to earn its place.

The recipe has three steps.

  1. Greedy track.  We pick "anchors": the peaks, plus the most crowded cells
     thinned so no two anchors sit closer than SEP km.  Candidate links are
     short hops between anchors.  We repeatedly lay the link that serves the
     most people per kilometre (people within 1 km of the link) until enough
     of the population is served.  Links whose two ends are already on the
     network are allowed, but at a penalty: they buy redundancy, not reach.
     The result is a tree that reaches into the dense parts and no further.

  2. Closing the breaks.  A link that is the only way in/out is a "bridge":
     if it breaks, somewhere on the far side is stranded.  We measure the
     kilometres of bridge that would strand a peak and, while that is too
     much, we add the cheapest extra link that puts a bridge on a loop.
     A link that runs from one side of a branch to the other is short and
     cancels the whole branch, so we look for those first.

  3. Straightening the trips.  A tree wanders, so a trip between two nearby
     peaks can be much longer than the ground between them.  We measure the
     average detour over every pair of peaks and, while it is too high, we add
     the link that shortens the most trips per kilometre.

Only numpy and scipy are used, the answer is deterministic, and nothing but
city.json is read.
"""
import json, sys, heapq, time
import numpy as np
from scipy.spatial import cKDTree

# ---- tuning, fixed on the five practice cities ----
SEP = 2.2000          # km: closest two anchors may sit
MAXA = 520         # most anchors we bother with
SEGMAX = 12.0      # km: longest candidate link
KNN = 8            # neighbours per anchor that make a candidate link
COV_TARGET = 0.7000  # share of the population we try to serve
CYCLE_PEN = 1.2000   # how much we discount a link that only adds redundancy
CAND_K = 20        # neighbours per anchor considered as a closing link
CUT_CUT = 30.0     # km: longest closing link we will lay
DET_CUT = 6.0      # km: longest straightening link we will lay
CRIT_RATIO = 0.02  # share of the track that may strand a peak
DET_TARGET = 1.3600  # average detour we aim for
BUDGET = 420.0     # seconds we may spend; we always write a network before the limit

INF = 1e9


def seg_hit(tree, P, a, b, rad=1.0):
    """cells within rad of the segment a-b"""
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


class Net:
    """the network under construction: nodes are anchors, links carry km"""

    def __init__(self, A):
        self.A = A
        self.edges = {}
        self.adj = {}

    def add(self, i, j, L):
        if i == j:
            return False
        k = (i, j) if i < j else (j, i)
        if k in self.edges:
            return False
        self.edges[k] = L
        self.adj.setdefault(i, []).append((j, L))
        self.adj.setdefault(j, []).append((i, L))
        return True

    def length(self):
        return sum(self.edges.values())

    def dijkstra(self, src):
        dist = {src: 0.0}
        prev = {}
        pq = [(0.0, src)]
        while pq:
            d, u = heapq.heappop(pq)
            if d > dist.get(u, INF) + 1e-12:
                continue
            for v, w in self.adj.get(u, ()):
                nd = d + w
                if nd < dist.get(v, INF) - 1e-12:
                    dist[v] = nd
                    prev[v] = u
                    heapq.heappush(pq, (nd, v))
        return dist, prev

    def allpairs(self, n):
        D = np.full((n, n), INF)
        for s in range(n):
            d, _ = self.dijkstra(s)
            for k, v in d.items():
                if v < INF:
                    D[s][k] = v
        return D


def tree_shape(edges, m):
    """parent, depth, children and peak counts per subtree of the tree we grew"""
    adj = {}
    for a, b in edges:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    root = edges[0][0]
    parent = {root: root}
    depth = {root: 0}
    children = {u: [] for u in adj}
    order = [root]
    stack = [root]
    while stack:
        u = stack.pop()
        for v in adj.get(u, ()):
            if v not in parent:
                parent[v] = u
                depth[v] = depth[u] + 1
                children.setdefault(u, []).append(v)
                stack.append(v)
                order.append(v)
    sub = {u: (1 if u < m else 0) for u in order}
    for u in reversed(order):
        p = parent[u]
        if p != u:
            sub[p] += sub[u]
    return parent, depth, children, order, sub


def path_up(a, b, parent, depth):
    """the tree edges (as child nodes) on the path from a to b"""
    pa = []
    pb = []
    x, y = a, b
    while x != y:
        if depth[x] >= depth[y]:
            pa.append(x)
            x = parent[x]
        else:
            pb.append(y)
            y = parent[y]
    return pa, pb


def main(city_path, out_path):
    t0 = time.time()
    city = json.load(open(city_path))
    people = np.asarray(city["people"], float)
    P, W = people[:, :2], people[:, 2]
    total = W.sum()
    peaks = np.asarray(city["peaks"], float)
    m = len(peaks)
    tree = cKDTree(P)

    # ---- anchors: the peaks, plus the crowded cells thinned out ----
    ax = [peaks[i] for i in range(m)]
    treeA = cKDTree(np.asarray(ax))
    for i in np.argsort(-W, kind="stable"):
        if len(ax) >= MAXA or W[i] <= 0:
            break
        p = P[i]
        if treeA.query(p, k=1)[0] < SEP:
            continue
        ax.append(p)
        treeA = cKDTree(np.asarray(ax))
    A = np.asarray(ax, float)
    nA = len(A)

    net = Net(A)

    # ---- candidate links ----
    dA, nbA = cKDTree(A).query(A, k=min(KNN + 1, nA))
    pairs = set()
    for i in range(nA):
        for k in range(1, nbA.shape[1]):
            if dA[i][k] <= SEGMAX:
                pairs.add((min(i, int(nbA[i][k])), max(i, int(nbA[i][k]))))
    pairs = sorted(pairs)
    hits = [seg_hit(tree, P, A[i], A[j]) for i, j in pairs]
    offs = np.zeros(len(pairs) + 1, int)
    for k, h in enumerate(hits):
        offs[k + 1] = offs[k] + len(h)
    flat = np.concatenate(hits) if hits else np.zeros(0, int)
    gain = np.array([W[h].sum() for h in hits], float)
    seg_len = np.array([float(np.hypot(*(A[i] - A[j]))) for i, j in pairs])
    eu = np.array([p[0] for p in pairs])
    ev = np.array([p[1] for p in pairs])
    rev = {}
    for k in range(len(pairs)):
        for c in flat[offs[k]:offs[k + 1]]:
            rev.setdefault(int(c), []).append(k)

    # ---- step 1: greedy track ----
    aw = np.array([W[seg_hit(tree, P, A[i], A[i])].sum() for i in range(nA)], float)
    start = int(np.argmax(aw))
    inT = np.zeros(nA, bool)
    inT[start] = True
    covered = np.zeros(len(P), bool)
    for c in range(len(P)):
        if np.hypot(*(P[c] - A[start])) <= 1.0:
            covered[c] = True
    g = gain.copy()
    for k in range(len(pairs)):
        for c in flat[offs[k]:offs[k + 1]]:
            if covered[c]:
                g[k] -= W[c]
    cov = float(W[covered].sum())
    tree_edges = []
    while cov < COV_TARGET * total and time.time() - t0 < BUDGET:
        if len(pairs) == 0:
            break
        one = inT[eu] ^ inT[ev]
        both = inT[eu] & inT[ev]
        rt = np.where(one, g / np.maximum(seg_len, 1e-9), -1.0)
        rc = np.where(both, g / np.maximum(seg_len, 1e-9) * CYCLE_PEN, -1.0)
        if rt.max() <= 0.0 and rc.max() <= 0.0:
            break
        use_c = rc.max() > rt.max()
        k = int(np.argmax(rc if use_c else rt))
        if g[k] <= 0:
            break
        before = cov
        i, j = pairs[k]
        if not use_c:
            v = j if inT[i] else i
            inT[v] = True
            tree_edges.append((i, j))
        net.add(i, j, seg_len[k])
        for c in flat[offs[k]:offs[k + 1]]:
            if not covered[c]:
                covered[c] = True
                w = W[c]
                cov += w
                for kk in rev.get(int(c), ()):
                    g[kk] -= w
        if cov <= before:
            break

    # ---- every peak must be on the network: join the ones we did not reach ----
    if not inT[:m].all():
        adjA = {}
        for k, (i, j) in enumerate(pairs):
            adjA.setdefault(i, []).append((j, seg_len[k], k))
            adjA.setdefault(j, []).append((i, seg_len[k], k))
        dist = {}
        prev = {}
        pq = []
        for i in range(nA):
            if inT[i]:
                dist[i] = 0.0
                heapq.heappush(pq, (0.0, i))
        while pq:
            d, u = heapq.heappop(pq)
            if d > dist.get(u, INF) + 1e-12:
                continue
            for v, w, k in adjA.get(u, ()):
                nd = d + w
                if nd < dist.get(v, INF) - 1e-12:
                    dist[v] = nd
                    prev[v] = (u, k)
                    heapq.heappush(pq, (nd, v))
        for pk in range(m):
            if inT[pk]:
                continue
            u = pk
            chain = []
            while (u in prev) and (not inT[u]):
                p, k = prev[u]
                chain.append((p, u, seg_len[k]))
                u = p
            if not chain:
                # no route at all: run a straight line to the nearest point we have
                placed = np.flatnonzero(inT)
                j = int(placed[np.argmin(np.hypot(*(A[placed] - A[pk]).T))])
                L = float(np.hypot(*(A[j] - A[pk])))
                inT[pk] = True
                tree_edges.append((j, pk))
                net.add(j, pk, L)
                continue
            for a, b, L in reversed(chain):
                inT[b] = True
                tree_edges.append((a, b))
                net.add(a, b, L)

    # ---- step 2: close the breaks ----
    parent, depth, children, order, sub = tree_shape(tree_edges, m)
    total_peaks = sum(1 for u in order if u < m)
    crit = {u: (0 < sub[u] < total_peaks) for u in order if parent[u] != u}
    tree_edge_set = set(tuple(sorted(e)) for e in tree_edges)
    dA, nbA = cKDTree(A).query(A, k=min(CAND_K + 1, nA))
    chords = []
    info = []
    for i in order:
        for k in range(1, nbA.shape[1]):
            j = int(nbA[i][k])
            if j not in parent or dA[i][k] > CUT_CUT:
                continue
            key = (min(i, j), max(i, j))
            if key in net.edges:
                continue
            pa, pb = path_up(i, j, parent, depth)
            edges_on = [u for u in pa + pb if parent[u] != u]
            if edges_on:
                info.append((key[0], key[1], edges_on))
    for _ in range(400):
        if time.time() - t0 > BUDGET:
            break
        covered_edges = set()
        for (i, j) in chords:
            pa, pb = path_up(i, j, parent, depth)
            for u in pa + pb:
                if parent[u] != u:
                    covered_edges.add(tuple(sorted((u, parent[u]))))
        left = []
        for u in order:
            p = parent[u]
            if p != u and crit[u] and tuple(sorted((u, p))) not in covered_edges:
                left.append((u, net.edges[tuple(sorted((u, p)))]))
        crit_km = sum(x[1] for x in left)
        if crit_km <= CRIT_RATIO * net.length():
            break
        cands = list(info)
        for (u, km) in left:
            sn = [u]
            stack = [u]
            while stack:
                x = stack.pop()
                for v in children.get(x, ()):
                    sn.append(v)
                    stack.append(v)
            sset = set(sn)
            rest = [x for x in order if x not in sset]
            if not rest or not sn:
                continue
            ktr = cKDTree(A[rest])
            best = None
            for x in sn:
                dd, idx = ktr.query(A[x], k=1)
                dd = float(np.atleast_1d(dd)[0])
                idx = int(np.atleast_1d(idx)[0])
                if dd < CUT_CUT and (best is None or dd < best[0]):
                    best = (dd, idx)
            if best is None:
                continue
            b = rest[best[1]]
            key = (min(sn[0], b), max(sn[0], b))
            if key in net.edges:
                continue
            pa, pb = path_up(key[0], key[1], parent, depth)
            edges_on = [u for u in pa + pb if parent[u] != u]
            if edges_on:
                cands.append((key[0], key[1], edges_on))
        pick = None
        for (i, j, edges_on) in cands:
            if (i, j) in net.edges:
                continue
            L = float(np.hypot(*(A[i] - A[j])))
            red = 0.0
            for u in edges_on:
                pe = tuple(sorted((u, parent[u])))
                if crit[u] and pe not in covered_edges:
                    red += net.edges[pe]
            if red <= 1e-9:
                continue
            sc = red / L
            if pick is None or sc > pick[0]:
                pick = (sc, i, j)
        if pick is None:
            break
        net.add(pick[1], pick[2], float(np.hypot(*(A[pick[1]] - A[pick[2]]))))
        chords.append((pick[1], pick[2]))

    # ---- step 3: straighter trips ----
    DAA = net.allpairs(nA)
    DP = DAA[:m][:, :m]
    straight = np.hypot(*(A[:m][:, None, :] - A[:m][None, :, :]).T)
    iu = np.triu_indices(m, 1)

    def detour():
        return float((DP[iu] / np.maximum(straight[iu], 1e-9)).mean())

    dA, nbA = cKDTree(A).query(A, k=min(CAND_K + 1, nA))
    cands = set()
    for i in range(nA):
        for k in range(1, nbA.shape[1]):
            if dA[i][k] <= DET_CUT:
                cands.add((min(i, int(nbA[i][k])), max(i, int(nbA[i][k]))))
    cands = sorted(cands)
    for _ in range(400):
        if time.time() - t0 > BUDGET:
            break
        if detour() <= DET_TARGET:
            break
        pick = None
        for (i, j) in cands:
            if (i, j) in net.edges:
                continue
            L = float(np.hypot(*(A[i] - A[j])))
            a1 = DAA[:m][:, i][:, None] + L + DAA[:m][:, j][None, :]
            a2 = DAA[:m][:, j][:, None] + L + DAA[:m][:, i][None, :]
            newD = np.minimum(DP, np.minimum(a1, a2))
            red = float((DP - newD).sum()) / 2.0
            if red <= 1e-9:
                continue
            sc = red / L
            if pick is None or sc > pick[0]:
                pick = (sc, i, j, L)
        if pick is None:
            break
        _, i, j, L = pick
        net.add(i, j, L)
        DAA = np.minimum(DAA, DAA[:, i][:, None] + L + DAA[j][None, :])
        DAA = np.minimum(DAA, DAA[:, j][:, None] + L + DAA[i][None, :])
        DP = DAA[:m][:, :m]

    json.dump({"nodes": A.tolist(),
               "links": [[int(a), int(b)] for (a, b) in net.edges],
               "peaks": list(range(m))},
              open(out_path, "w"))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
