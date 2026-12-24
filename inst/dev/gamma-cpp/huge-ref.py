# Exact log P, log Q and their derivatives by log x and the shape, at huge
# shapes, by integrating the gamma density from x away from its mode.
from mpmath import mp, mpf, exp, log, loggamma, digamma, quad, sqrt, log1p, expm1, nstr
import math
mp.dps = 80
print("a,log_x,at,lp,lp_x,lp_a,lq,lq_x,lq_a")
for a in (1e2, 1e3, 1e4, 1e6, 1e8, 1e10, 1e12, 1e15, 1e18):
    r = math.sqrt(a)
    for at, x in (("ratio 0.4", .4*a), ("ratio 0.999", .999*a), ("z -3", a-3*r), ("z -0.5", a-.5*r), ("z 0.2", a+.2*r), ("z 3", a+3*r), ("ratio 1.001", 1.001*a), ("ratio 2", 2*a)):
        lx = math.log(x); A = mpf(a); X = exp(mpf(lx)); up = X > A
        L = min(sqrt(A), 1/abs(A/X-1)) if X != A else sqrt(A)
        lf0 = A*log(X)-X-loggamma(A); psi = digamma(A)
        g = lambda s: exp((A-1)*log1p(s/X)-s)
        end = 250*L if up else -min(250*L, X*(1-mpf(10)**-30))
        cuts = [end*k/40 for k in range(41)]
        I = abs(quad(g, cuts)); J = abs(quad(lambda s: g(s)*(log(X+s)-psi), cuts))
        la = lf0-log(X)+log(I); da = J*(1 if True else 1)/I
        num = quad(lambda s: g(s)*(log(X+s)-psi), cuts)/quad(g, cuts)
        lam = exp(lf0-la)*(-1 if up else 1); o = log(-expm1(la)); w = -1/expm1(-la) if la < 0 else 0
        t = [la, lam, num]; u = [o, lam*w, num*w]
        lp, lq = (u, t) if up else (t, u)
        print(",".join([repr(a), repr(lx), at] + [nstr(v, 17) for v in lp+lq]))
