"""Simulations for the figures: simple random walk on percolation clusters of the
Cayley graph of the right-angled pentagon reflection group (the {4,5} tiling) and,
for comparison, of the 5-regular tree.  Standard library only.

A group element is stored as its lexicographically least reduced word (bytes over
0..4).  Its length is the graph distance from the identity.  The open/closed state
of an edge is a hash of (seed, shorter end, generator), so a percolation
configuration is sampled exactly, on demand.
"""
import json, random, sys
from hashlib import blake2b
from multiprocessing import Pool

PENTAGON = {(i, (i + 1) % 5) for i in range(5)} | {((i + 1) % 5, i) for i in range(5)}
TREE = set()
GRAPHS = {"pentagon": PENTAGON, "tree": TREE}


def mult(w, s, com):
    """Return the normal form of w*s."""
    n = len(w)
    i = n - 1
    pos = n
    while i >= 0:
        t = w[i]
        if t == s:
            return w[:i] + w[i + 1:]
        if (t, s) not in com:
            break
        if t > s:
            pos = i
        i -= 1
    return w[:pos] + bytes((s,)) + w[pos:]


class Cluster:
    def __init__(self, graph, p, seed):
        self.com = GRAPHS[graph]
        self.thr = int(p * 2.0 ** 64)
        self.key = seed.to_bytes(8, "little")
        self.cache = {}

    def nbrs(self, v):
        """Open neighbours of v."""
        out = self.cache.get(v)
        if out is None:
            out = []
            for s in range(5):
                u = mult(v, s, self.com)
                base = v if len(v) < len(u) else u
                h = blake2b(base + bytes((s,)), digest_size=8, key=self.key).digest()
                if p_is_one(self.thr) or int.from_bytes(h, "little") < self.thr:
                    out.append(u)
            self.cache[v] = out
        return out

    def large(self, size):
        seen = {b""}
        stack = [b""]
        while stack:
            v = stack.pop()
            for u in self.nbrs(v):
                if u not in seen:
                    seen.add(u)
                    stack.append(u)
                    if len(seen) >= size:
                        return True
        return False


def p_is_one(thr):
    return thr >= 2 ** 64 - 1


def walk(cl, n, rng):
    v = b""
    path = [v]
    for _ in range(n):
        nb = cl.nbrs(v)
        v = nb[rng.randrange(len(nb))]
        path.append(v)
    return path


def speed_job(a):
    graph, p, n, m, base = a
    rng = random.Random(base)
    vals = []
    seed = base * 100000
    while len(vals) < m:
        seed += 1
        cl = Cluster(graph, p, seed)
        if not cl.large(600):
            continue
        cl.cache = {}
        path = walk(cl, n, rng)
        vals.append((len(path[n]) - len(path[n // 3])) / (n - n // 3))
    mean = sum(vals) / m
    var = sum((x - mean) ** 2 for x in vals) / (m - 1)
    return {"graph": graph, "p": p, "n": n, "m": m, "mean": mean, "se": (var / m) ** 0.5}


def path_job(a):
    graph, p, n, seed = a
    rng = random.Random(seed)
    while True:
        seed += 1
        cl = Cluster(graph, p, seed)
        if cl.large(600):
            break
    path = walk(cl, n, rng)
    return {"graph": graph, "p": p, "dist": [len(path[k]) for k in range(0, n + 1, 10)]}


def wall(v, u, com):
    """The reflection g s g^{-1} carried by the edge (v,u), as a normal form."""
    base, far = (v, u) if len(v) < len(u) else (u, v)
    s = next(t for t in range(5) if mult(base, t, com) == far)
    r = mult(base, s, com)
    for t in reversed(base):
        r = mult(r, t, com)
    return r


def dist(x, y, com):
    w = y
    for t in x:            # x^{-1} y : multiply on the left, letter by letter
        w = left(t, w, com)
    return len(w)


def left(s, w, com):
    r = bytes((s,))
    for t in w:
        r = mult(r, t, com)
    return r


def wall_job(a):
    """Degree-biased estimate of Q(W_j = W_0) and of E_Q A_j(o), j = 1..J."""
    graph, p, J, m, base = a
    com = GRAPHS[graph]
    rng = random.Random(base)
    seed = base * 10000000
    got = 0
    wsum = 0.0
    hit = [0.0] * (J + 1)
    inc = [0.0] * (J + 1)
    checked = 0
    while got < m:
        seed += 1
        cl = Cluster(graph, p, seed)
        deg = len(cl.nbrs(b""))
        if deg == 0 or not cl.large(150):
            continue
        got += 1
        wsum += deg
        path = walk(cl, J + 1, rng)
        w0 = wall(path[0], path[1], com)
        x1 = path[1]
        for j in range(1, J + 1):
            same = wall(path[j], path[j + 1], com) == w0
            step = len(path[j + 1]) - len(path[j])
            inc[j] += deg * step
            if same:
                hit[j] += deg
            if got % 500 == 0 and j <= 12:
                # increments seen from o and from X_1 differ exactly on the wall of oX_1
                other = dist(x1, path[j + 1], com) - dist(x1, path[j], com)
                assert (step != other) == same, (path[: j + 2],)
                checked += 1
    return {"graph": graph, "p": p, "J": J, "m": m, "wsum": wsum, "hit": hit,
            "inc": inc, "checked": checked}


def run(job):
    kind, args = job
    return kind, {"speed": speed_job, "path": path_job, "wall": wall_job}[kind](args)


if __name__ == "__main__":
    quick = len(sys.argv) > 1 and sys.argv[1] == "quick"
    jobs = []
    k = 1
    for p in [0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.70, 0.80, 0.90, 1.0]:
        jobs.append(("speed", ("pentagon", p, 3000, 8 if quick else 200, k)))
        k += 1
        jobs.append(("speed", ("tree", p, 3000, 8 if quick else 200, k)))
        k += 1
    for p in [0.40, 0.60, 0.90]:
        jobs.append(("path", ("pentagon", p, 4000, k)))
        k += 1
    for p in [0.45, 0.60, 0.90]:
        for c in range(2 if quick else 6):
            jobs.append(("wall", ("pentagon", p, 40, 600 if quick else 40000, 1000 + k)))
            k += 1
    with Pool(3) as pool:
        for kind, res in pool.imap_unordered(run, jobs):
            print(json.dumps([kind, res]), flush=True)
