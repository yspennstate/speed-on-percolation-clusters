"""Write the TikZ pictures: the pentagon tiling and its dual Cayley graph in the
disc, one percolation cluster with a walk on it, and the plots made from
sim_results.jsonl (the output of sim.py).  Standard library only.
"""
import cmath
import json
import math
import random

from sim import Cluster, PENTAGON, mult, walk

R = 3.9                                   # radius of the disc in cm
cr = math.cos(math.pi / 4) / math.sin(math.pi / 5)       # cosh of the inradius
t = math.tanh(math.acosh(cr) / 2)
CENT = [(1 + t * t) / (2 * t) * cmath.exp(2j * math.pi * i / 5) for i in range(5)]
RHO = (1 - t * t) / (2 * t)


def refl(i, z):
    return CENT[i] + RHO ** 2 / (z - CENT[i]).conjugate()


def act(w, z):
    for s in reversed(w):
        z = refl(s, z)
    return z


def ends(i):
    """Ideal end points of the line carrying side i."""
    d = abs(CENT[i])
    phi = math.acos(1 / d)
    a = cmath.phase(CENT[i])
    return cmath.exp(1j * (a - phi)), cmath.exp(1j * (a + phi))


def P(z):
    return "(%.3f,%.3f)" % (R * z.real, R * z.imag)


def geodesic(a, b, n=24):
    """TikZ path along the geodesic with ideal end points a, b."""
    if abs(a + b) < 1e-9:
        return P(a) + " -- " + P(b)
    c = 2 * a * b / (a + b)
    ta, tb = cmath.phase(a - c), cmath.phase(b - c)
    d = (tb - ta + math.pi) % (2 * math.pi) - math.pi
    r = abs(a - c)
    return " -- ".join(P(c + r * cmath.exp(1j * (ta + d * k / n))) for k in range(n + 1))


def ball(L):
    level = [b""]
    seen = {b""}
    out = [b""]
    for _ in range(L):
        nxt = []
        for w in level:
            for s in range(5):
                u = mult(w, s, PENTAGON)
                if u not in seen:
                    seen.add(u)
                    nxt.append(u)
        level = nxt
        out += nxt
    return out


def walls(L):
    out = {}
    for w in ball(L):
        for s in range(5):
            a, b = (act(w, z) for z in ends(s))
            a, b = a / abs(a), b / abs(b)
            key = frozenset(((round(a.real, 5), round(a.imag, 5)),
                             (round(b.real, 5), round(b.imag, 5))))
            if abs(a - b) > 0.035:
                out[key] = (a, b)
    return list(out.values())


def disc_start():
    return [r"\begin{tikzpicture}[line cap=round,line join=round]",
            r"\draw[black!60] (0,0) circle (%.3f);" % R]


def tiling():
    L = disc_start()
    for a, b in walls(5):
        L.append(r"\draw[black!30,line width=0.3pt] %s;" % geodesic(a, b))
    V = ball(5)
    pos = {w: act(w, 0j) for w in V}
    for w in V:
        for s in range(5):
            u = mult(w, s, PENTAGON)
            if u in pos and len(u) > len(w):
                L.append(r"\draw[black,line width=%.2fpt] %s -- %s;"
                         % (max(0.25, 0.9 - 0.13 * len(w)), P(pos[w]), P(pos[u])))
    for w in V:
        if len(w) <= 3:
            L.append(r"\fill %s circle (%.3f);" % (P(pos[w]), 0.055 - 0.011 * len(w)))
    # the line carrying side 0, drawn on top
    a, b = ends(0)
    L.append(r"\draw[black,line width=1.8pt] %s;" % geodesic(a, b, 48))
    L.append(r"\end{tikzpicture}")
    open("fig_tiling.tex", "w").write("\n".join(L) + "\n")


def cluster():
    V = ball(6)
    inside = set(V)
    pos = {w: act(w, 0j) for w in V}
    seed = 0
    while True:
        seed += 1
        cl = Cluster("pentagon", 0.55, seed)
        comp = {b""}
        stack = [b""]
        while stack:
            v = stack.pop()
            for u in cl.nbrs(v):
                if u in inside and u not in comp:
                    comp.add(u)
                    stack.append(u)
        if len(comp) > 250 and len(cl.nbrs(b"")) >= 2:
            break
    path = walk(cl, 120, random.Random(7))
    L = disc_start()
    for w in V:
        for u in cl.nbrs(w):
            if u in inside and len(u) > len(w):
                col = "black!55" if w in comp else "black!22"
                L.append(r"\draw[%s,line width=%.2fpt] %s -- %s;"
                         % (col, max(0.2, 0.75 - 0.1 * len(w)), P(pos[w]), P(pos[u])))
    used = set()
    for a, b in zip(path, path[1:]):
        if a in pos and b in pos and frozenset((a, b)) not in used:
            used.add(frozenset((a, b)))
            L.append(r"\draw[black,line width=%.2fpt] %s -- %s;"
                     % (max(1.0, 2.5 - 0.3 * min(len(a), len(b))), P(pos[a]), P(pos[b])))
    L.append(r"\fill[black] %s circle (0.075);" % P(0j))
    L.append(r"\end{tikzpicture}")
    open("fig_cluster.tex", "w").write("\n".join(L) + "\n")


class Plot:
    def __init__(self, xlim, ylim, xticks, yticks, xlab, ylab, W=10.0, H=5.6):
        self.x0, self.x1 = xlim
        self.y0, self.y1 = ylim
        L = [r"\begin{tikzpicture}[line cap=round,line join=round]"]
        L.append(r"\draw (0,0) -- (%g,0) (0,0) -- (0,%g);" % (W, H))
        self.W, self.H = W, H
        for x in xticks:
            L.append(r"\draw (%.3f,0) -- ++(0,-0.08) node[below,font=\small] {%g};"
                     % (self.X(x), x))
        for y, lab in yticks:
            L.append(r"\draw (0,%.3f) -- ++(-0.08,0) node[left,font=\small] {%s};"
                     % (self.Y(y), lab))
        L.append(r"\node[font=\small] at (%g,-0.85) {%s};" % (W / 2, xlab))
        L.append(r"\node[font=\small,rotate=90] at (-1.25,%g) {%s};" % (H / 2, ylab))
        self.L = L

    def X(self, x):
        return (x - self.x0) / (self.x1 - self.x0) * self.W

    def Y(self, y):
        return (y - self.y0) / (self.y1 - self.y0) * self.H

    def line(self, pts, style):
        self.L.append(r"\draw[%s] %s;" % (style, " -- ".join(
            "(%.3f,%.3f)" % (self.X(x), self.Y(y)) for x, y in pts)))

    def dot(self, x, y, style, r=0.06, se=0.0):
        if se:
            self.L.append(r"\draw[%s] (%.3f,%.3f) -- (%.3f,%.3f);"
                          % (style, self.X(x), self.Y(y - 2 * se), self.X(x), self.Y(y + 2 * se)))
        self.L.append(r"\fill[%s] (%.3f,%.3f) circle (%g);" % (style, self.X(x), self.Y(y), r))

    def key(self, x, y, style, text):
        self.L.append(r"\draw[%s] (%.3f,%.3f) -- ++(0.6,0) node[right,black,font=\small] {%s};"
                      % (style, x, y, text))

    def save(self, name):
        open(name, "w").write("\n".join(self.L + [r"\end{tikzpicture}"]) + "\n")


def tree_speed(p):
    """Lyons-Pemantle-Peres speed for offspring law Binomial(4,p)."""
    q = 0.0
    for _ in range(100000):
        q = (1 - p + p * q) ** 4
    return sum(math.comb(4, k) * p ** k * (1 - p) ** (4 - k) * (k - 1) / (k + 1)
               * (1 - q ** (k + 1)) / (1 - q * q) for k in range(5))


def plots(stats):
    res = [json.loads(line) for line in open("sim_results.jsonl")]
    sp = [r for k, r in res if k == "speed"]
    pl = Plot((0.25, 1.0), (0, 0.65), [0.25, 0.4, 0.55, 0.7, 0.85, 1.0],
              [(y / 10, "%.1f" % (y / 10)) for y in range(7)], "$p$", "speed")
    pl.line([(0.26 + 0.74 * k / 300, tree_speed(0.26 + 0.74 * k / 300)) for k in range(301)],
            "black!55")
    for g, col in (("tree", "black!55"), ("pentagon", "black")):
        pts = sorted((r["p"], r["mean"], r["se"]) for r in sp if r["graph"] == g)
        if g == "pentagon":
            pl.line([(p, m) for p, m, _ in pts], col + ",densely dashed")
        for p, m, se in pts:
            pl.dot(p, m, col, se=se)
            extra = " exact=%.4f" % tree_speed(p) if g == "tree" else ""
            stats.append("speed %s p=%.2f mean=%.4f se=%.4f%s" % (g, p, m, se, extra))
    pl.key(0.4, 5.3, "black,densely dashed", r"$\{4,5\}$ tiling")
    pl.key(0.4, 4.8, "black!55", "$5$-regular tree")
    pl.save("fig_speed.tex")

    agg = {}
    for k, r in res:
        if k == "wall":
            a = agg.setdefault(r["p"], [0.0, [0.0] * (r["J"] + 1), [0.0] * (r["J"] + 1), 0, 0])
            a[0] += r["wsum"]
            a[1] = [x + y for x, y in zip(a[1], r["hit"])]
            a[2] = [x + y for x, y in zip(a[2], r["inc"])]
            a[3] += r["m"]
            a[4] += r["checked"]
    cols = {0.45: "black!45", 0.6: "black,densely dashed", 0.9: "black"}
    J = 40
    pl = Plot((0, J), (-3.6, 0), [0, 10, 20, 30, 40],
              [(-3, "$10^{-3}$"), (-2, "$10^{-2}$"), (-1, "$10^{-1}$"), (0, "$1$")],
              "$j$", "frequency of $\\{W_j=W_0\\}$")
    for i, p in enumerate(sorted(agg)):
        w, hit, inc, m, chk = agg[p]
        pts = [(j, math.log10(hit[j] / w)) for j in range(1, J + 1) if hit[j] / w > 10 ** -3.6]
        pl.line(pts, cols[p])
        for x, y in pts:
            pl.dot(x, y, cols[p], r=0.035)
        pl.key(6.5, 5.3 - 0.5 * i, cols[p], "$p=%g$" % p)
        stats.append("wall p=%g samples=%d lemma_checks=%d hit1=%.4f hit10=%.4f hit40=%.5f"
                     % (p, m, chk, hit[1] / w, hit[10] / w, hit[J] / w))
    pl.save("fig_wallhit.tex")

    pl = Plot((0, J), (0, 0.5), [0, 10, 20, 30, 40],
              [(y / 10, "%.1f" % (y / 10)) for y in range(6)], "$j$",
              "mean of $A_j(o)$")
    for i, p in enumerate(sorted(agg)):
        w, hit, inc, m, chk = agg[p]
        pts = [(j, inc[j] / w) for j in range(1, J + 1)]
        pl.line(pts, cols[p])
        for x, y in pts:
            pl.dot(x, y, cols[p], r=0.035)
        limit = next(r["mean"] for r in sp if r["graph"] == "pentagon" and r["p"] == p)
        pl.line([(0, limit), (J, limit)], cols[p].split(",")[0] + ",dotted")
        pl.key(6.5, 5.6 - 0.45 * i, cols[p], "$p=%g$" % p)
        stats.append("inc p=%g j1=%.4f j40=%.4f mean_j31_40=%.4f speed=%.4f"
                     % (p, inc[1] / w, inc[J] / w, sum(inc[31:]) / 10 / w, limit))
    pl.save("fig_increment.tex")

    paths = sorted((r["p"], r["dist"]) for k, r in res if k == "path")
    top = max(max(d) for _, d in paths)
    top = 200 * (top // 200 + 1)
    pl = Plot((0, 4000), (0, top), [0, 1000, 2000, 3000, 4000],
              [(y, "%d" % y) for y in range(0, top + 1, top // 4)], "number of steps $n$",
              "$d(o,X_n)$")
    cols = {0.4: "black!45", 0.6: "black,densely dashed", 0.9: "black"}
    for i, (p, d) in enumerate(paths):
        pl.line([(10 * k, v) for k, v in enumerate(d)], cols[p] + ",line width=0.6pt")
        pl.key(0.5, 5.4 - 0.5 * i, cols[p], "$p=%g$" % p)
        stats.append("path p=%g end=%d" % (p, d[-1]))
    pl.save("fig_paths.tex")


if __name__ == "__main__":
    tiling()
    cluster()
    stats = []
    plots(stats)
    open("stats.txt", "w").write("\n".join(stats) + "\n")
    print("\n".join(stats))
