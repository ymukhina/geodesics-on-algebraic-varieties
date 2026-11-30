import itertools, os, re, time
from sympy import symbols, Matrix, Derivative, fraction, expand, cancel, diff, var
from DifferentialAlgebra import DifferentialRing

t = var('t')
TIMEOUT, MEMOUT = 300, 3000


def jet(fs, k):
    return [f(t) if k == 0 else Derivative(f(t), t, k) for f in fs]


def implicit_geodesic(F, xs):
    X = jet(xs, 0)
    G = [g(*X) for g in F]
    rows = [jet(xs, 2)] + [[diff(g, x) for x in X] for g in G]
    M = Matrix(rows)
    r = M.rows
    minors = [expand(M[:, list(cols)].det()) for cols in itertools.combinations(range(M.cols), r)]
    return [expand(g) for g in G] + [m for m in minors if m != 0]


def implicit_pregeodesic(F, xs):
    X = jet(xs, 0)
    g = F[0](*X)
    M = Matrix([jet(xs, 2), jet(xs, 1), [diff(g, x) for x in X]])
    return [expand(g), expand(M.det())]


def parametric_geodesic(phi, ss):
    m = len(ss)
    s = symbols('s1:%d' % (m + 1)); ds = symbols('ds1:%d' % (m + 1)); dds = symbols('dds1:%d' % (m + 1))
    f = [cancel(fk) for fk in phi(s)]
    J = Matrix([[cancel(diff(fk, si)) for si in s] for fk in f])
    c = Matrix([cancel(sum(diff(J[k, j], s[l]) * ds[j] * ds[l] for j in range(m) for l in range(m)))
                for k in range(len(f))])
    h = (J.T * J).applyfunc(cancel)
    b = (J.T * c).applyfunc(cancel)
    D = cancel(h.det(method="berkowitz"))
    eqs = []
    for i in range(m):
        hi = h.copy(); hi[:, i] = -b
        Ri = cancel(cancel(hi.det(method="berkowitz")) / D)
        num, den = fraction(cancel(dds[i] - Ri))
        eqs.append(expand(num))
    sub = {}
    for i in range(m):
        sub[s[i]] = ss[i](t); sub[ds[i]] = Derivative(ss[i](t), t); sub[dds[i]] = Derivative(ss[i](t), t, 2)
    return [expand(e.xreplace(sub)) for e in eqs]


def rankings(vs):
    out = []
    for p in itertools.permutations(vs):
        out.append(list(p))
    for p in itertools.permutations(vs):
        out.append([list(p)])
    if len(vs) == 3:
        for p in itertools.permutations(vs):
            out.append([[p[0]], [p[1], p[2]]])
        for p in itertools.permutations(vs):
            out.append([[p[0], p[1]], [p[2]]])
    return out


def ranking_name(blocks):
    def nm(b):
        if isinstance(b, list):
            if len(b) == 1:
                return nm(b[0])
            return "[" + ", ".join(nm(e) for e in b) + "]"
        return str(b)
    if len(blocks) == 1 and isinstance(blocks[0], list) and len(blocks[0]) > 1:
        return "[" + nm(blocks[0]) + "]"
    return "[" + ", ".join(nm(b) for b in blocks) + "]"


def pretty(e):
    e = re.sub(r"Derivative\((\w+)\(t\), t\)", r"\1'", e)
    e = re.sub(r"Derivative\((\w+)\(t\), \(t, 2\)\)", r"\1''", e)
    e = re.sub(r"Derivative\((\w+)\(t\), \(t, (\d+)\)\)", r"\1^(\2)", e)
    return e.replace("(t)", "").replace("**", "^")


def decompose(variety, kind, eqs, all_rankings):
    folder = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "output",
                          "implicit" if kind.startswith("implicit") else "parametric")
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, "%s__%s.txt" % (variety, kind)), "w") as out:
        def w(line=""):
            print(line, file=out)
            print(line, flush=True)
        w("# Rosenfeld-Groebner decompositions: %s, %s" % (variety, kind.replace("_", " ")))
        w("# DifferentialAlgebra 5.1; time limit %d s and memory limit %d MB per ranking" % (TIMEOUT, MEMOUT))
        w("# system:")
        for e in eqs:
            w("#     %s = 0" % pretty(str(e)))
        w()
        for blocks in all_rankings:
            name = ranking_name(blocks)
            R = DifferentialRing(derivations=[t], blocks=blocks)
            start = time.time()
            w("#" * 72)
            try:
                comps = R.RosenfeldGroebner(eqs, timeout=TIMEOUT, memout=MEMOUT)
                sec = round(time.time() - start, 2)
                w("# ranking %s   ->   %d components, %.2f s" % (name, len(comps), sec))
                w("#" * 72)
                for i, C in enumerate(comps, 1):
                    w("\n--- component %d/%d " % (i, len(comps)) + "-" * 40)
                    for e in C.equations():
                        w("    %s" % pretty(str(e)))
            except Exception as err:
                sec = round(time.time() - start, 1)
                w("# ranking %s   ->   stopped after %.0f s (%s)" % (name, sec, str(err).strip()[:200]))
                w("#" * 72)
            w()
            out.flush()
