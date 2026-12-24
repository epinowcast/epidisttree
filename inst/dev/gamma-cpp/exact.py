# The probe's values and gradients against 60-digit arithmetic.
import json, math
from mpmath import mp, mpf, log, exp, loggamma
mp.dps = 60
def P(a, x):
    t = mpf(1); s = t; n = a
    while t > s * mpf(10) ** -65:
        n += 1; t *= x / n; s += t
    return exp(a * log(x) - x - loggamma(a + 1)) * s
def Q(a, x):
    c = mpf(10) ** 900; b = x + 1 - a; d = 1 / b; h = d; i = 0
    while True:
        i += 1; an = -i * (i - a); b += 2; q = an * d + b
        d = 1 / (q if q != 0 else mpf(10) ** -900); c = b + an / c; h *= d * c
        if abs(d * c - 1) < mpf(10) ** -58 or i > 200000: break
    return exp(a * log(x) - x - loggamma(a)) * h
def lcdf(lx, a): return log(P(a, exp(lx)))
def lccdf(lx, a):
    x = exp(lx)
    return log(Q(a, x)) if x > a + 1 + 3 * a ** 0.5 and x > 2 else log(1 - P(a, x))
pts = json.load(open("p.json"))["params_r"]; h = mpf(10) ** -20
read = lambda f: [[float(v) for v in l.split(",")] for l in open(f) if l[0] != "#" and not l.startswith("lp")]
for k, f, nm in ((1, lcdf, "lcdf"), (2, lccdf, "lccdf")):
    ref = []
    for lx, a in pts:
        lx, a = mpf(lx), mpf(a)
        ref.append([float(f(lx, a)), float((f(lx + h, a) - f(lx - h, a)) / (2 * h)), float((f(lx, a + h * a) - f(lx, a - h * a)) / (2 * h * a))])
    r = {v: read(f"probe-{v}-{k}.csv") for v in ("base", "both")}
    for v in r:
        for j, what in enumerate(("value", "by log x", "by shape")):
            e = [(abs(s[j] - t[j]) / max(abs(t[j]), 1e-12) if math.isfinite(s[j]) else math.inf, p) for s, t, p in zip(r[v], ref, pts)]
            e.sort(reverse=True); bad = [z for z in e if z[0] > 1e-6]
            print("EXACT", nm, v, what, "points", len(e), "relative error above 1e-6:", len(bad), "| largest", "%.2g" % e[0][0], "at x %.4g shape %.4g" % (math.exp(e[0][1][0]), e[0][1][1]), "| not finite", sum(math.isinf(z[0]) for z in e))
    print("SAME", nm, "largest gap in value between headers", max(abs(p[0] - q[0]) for p, q in zip(r["base"], r["both"])))
    for v in r:
        for j, what in enumerate(("value", "by log x", "by shape")):
            for s, t, p in zip(r[v], ref, pts):
                if abs(s[j] - t[j]) > 1e-6 * abs(t[j]) and abs(t[j]) > 0:
                    print("OFF", nm, v, what, "x %.5g shape %.4g" % (math.exp(p[0]), p[1]), "exact %.4g" % t[j], "absolute error %.2g relative %.2g" % (abs(s[j] - t[j]), abs(s[j] / t[j] - 1)))
