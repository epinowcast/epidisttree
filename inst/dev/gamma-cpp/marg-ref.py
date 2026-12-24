# Exact log CDF at 5 days of a gamma delay with a uniform primary window of a
# day, and its derivatives by the shape and rate, at large shapes.
from mpmath import mp, mpf, exp, log, loggamma, quad, sqrt, log1p, nstr
mp.dps = 90
def P(a, x):
    up = x > a; L = min(sqrt(a), 1/abs(a/x-1)) if x != a else sqrt(a)
    end = 300*L if up else -min(300*L, x*(1-mpf(10)**-30))
    v = abs(quad(lambda s: exp((a-1)*log1p(s/x)-s), [end*k/40 for k in range(41)]))*exp((a-1)*log(x)-x-loggamma(a))
    return 1-v if up else v
def F(a, r):
    g = lambda t: t*P(a, r*t)-a/r*P(a+1, r*t)
    return log(g(mpf(5))-g(mpf(4)))
print("a,rate,z,lp,by_a,by_rate")
for a in (1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8):
    for z in (-3, -.5, .2, 3):
        r = (a+z*a**.5)/5; A, R = mpf(a), mpf(r); h = mpf(10)**-25
        print(",".join([repr(a), repr(r), repr(z)]+[nstr(v, 15) for v in (F(A, R), (F(A*(1+h), R)-F(A*(1-h), R))/(2*h*A), (F(A, R*(1+h))-F(A, R*(1-h)))/(2*h*R))]))
