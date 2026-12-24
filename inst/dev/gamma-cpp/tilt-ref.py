# Exact elements of primarycensored_tilt_pair() for a gamma delay at 5 days
# with a tilt of 0.1, and their derivatives in the shape.
from mpmath import mp, mpf, exp, log, loggamma, digamma, quad, sqrt, log1p, expm1, nstr
mp.dps = 80
print("a,rate,z,lt,lt_a,lu,lu_a")
for a in (100, 500, 1000, 1e4, 1e5, 1e6, 1e7):
    for z in (-3, -.5, .2, 3):
        a = float(a); rate = (a+z*a**.5)/5+.1; A = mpf(a); R = mpf(rate); X = (R-mpf(.1))*5; up = X > A
        L = min(sqrt(A), 1/abs(A/X-1)); g = lambda s: exp((A-1)*log1p(s/X)-s)
        end = 250*L if up else -min(250*L, X*(1-mpf(10)**-30)); c = [end*k/40 for k in range(41)]
        G = quad(g, c); d = quad(lambda s: g(s)*(log(X+s)-digamma(A)), c)/G; la = (A-1)*log(X)-X-loggamma(A)+log(abs(G))
        t = (la, d); o = (log(-expm1(la)), -d/expm1(-la)); p, q = (o, t) if up else (t, o); m = -log1p(-mpf(.1)/R)
        print(",".join([repr(a), repr(rate), repr(z)]+[nstr(v, 15) for v in (p[0]+A*m, p[1]+m, q[0]+A*m, q[1]+m)]))
