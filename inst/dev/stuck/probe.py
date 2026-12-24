"""The density and gradient of the stuck chain's draws, with this build.
probe.py BINARY"""
import csv, json, random, subprocess, sys
exe, D = sys.argv[1], "inst/dev/stuck/"
z = json.load(open(D + "points.json")); X = z["x"]


def ev(pts):
    json.dump({"params_r": pts}, open("x.json", "w"))
    subprocess.run([exe, "log_prob", "unconstrained_params=x.json", "data",
                    "file=" + D + "data.json", "output", "file=o.csv",
                    "sig_figs=17"], check=True, stdout=subprocess.DEVNULL)
    return [[float(v) for v in r] for r in csv.reader(
        l for l in open("o.csv") if l[0] != "#" and not l.startswith("lp"))]


o = ev(X)
for k, r in enumerate(o):
    print("POINT", k + 1, " ".join("%.17g" % v for v in r))
print("LARGEST lp gap to the chain's lp__ %.3g" % max(abs(r[0] - l) for r, l in zip(o, z["lp"])))
H = [1e-3, 1e-4, 1e-5, 1e-6]
for k in (5, 8, 9, 30, 58):
    pts = [[v + (s * h if j == i else 0) for j, v in enumerate(X[k])]
           for i in range(12) for h in H for s in (1, -1)]
    q = ev(pts)
    for i in range(12):
        c = [(q[i * 8 + 2 * m][0] - q[i * 8 + 2 * m + 1][0]) / (2 * h) for m, h in enumerate(H)]
        print("DIFF draw", k + 1, "par", i + 1, "grad %.6g central" % o[k][1 + i], " ".join("%.6g" % v for v in c))
for k in (5, 8, 9, 58):
    for eps in (1e-2, 1e-3, 1e-4, 1e-5):
        random.seed(1); p = [random.gauss(0, 1) for _ in range(12)]; x = X[k]
        r = ev([x])[0]; H0 = r[0] - sum(a * a for a in p) / 2; e = []
        for _ in range(20):
            p = [a + eps / 2 * b for a, b in zip(p, r[1:])]; x = [a + eps * b for a, b in zip(x, p)]
            r = ev([x])[0]; p = [a + eps / 2 * b for a, b in zip(p, r[1:])]
            e.append(r[0] - sum(a * a for a in p) / 2 - H0)
        print("LEAP draw", k + 1, "eps", eps, " ".join("%.2g" % v for v in e[::4] + e[-1:]))
