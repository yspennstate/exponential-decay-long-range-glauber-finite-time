"""Checks the numerical claims of the paper in exact rational arithmetic (Python 3, standard library only);
two checks, marked float, are floating-point sanity checks and not part of any proof.

Each check names the place in the paper it supports: Section 2 (a finite random update) and
Appendix A (the critical density is nontrivial), including inequality (5), q(s) <= q0 + 3s/2.
"""
from fractions import Fraction as F
from math import factorial, exp

ok = True
def check(name, cond):
    global ok
    ok = ok and bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name)

def series(f, R=400):
    # partial sum r = 1..R-1 of a series with geometric terms; every tail used below is under 2^-300
    return sum(f(r) for r in range(1, R))

half = F(1, 2)
tol = F(1, 10 ** 90)

# ---- Section 2: W = sum_z J(z) = sum_r 4r 2^-r = 8 (4r sites at l1 distance r)
check('Sec 2: 4r sites at l1 distance r in Z^2 (r = 1..20)',
      all(sum(1 for a in range(-r, r + 1) for b in range(-r, r + 1) if abs(a) + abs(b) == r) == 4 * r for r in range(1, 21)))
check('Sec 2: W = 8', abs(series(lambda r: 4 * r * half ** r) - 8) < tol)

# ---- Appendix A: e^2, e^8, e^{3/2}
s2 = sum(F(2) ** k / factorial(k) for k in range(6))
check('App A: sum_{k<=5} 2^k/k! = 109/15, so e^2 > 109/15 > 7', s2 == F(109, 15) and s2 > 7)
e_part = sum(F(1, factorial(k)) for k in range(12))
e_tail = F(2, factorial(12))  # sum_{k>=12} 1/k! < 2/12!
check('App A: tail of the e series after k = 11 is below 2/12! < 1e-8', e_tail < F(1, 10 ** 8))
check('App A: e < 2.72', e_part + e_tail < F(272, 100))
check('App A: e^2 < 2.72^2 < 8', F(272, 100) ** 2 < 8)
x = F(3, 2)
part = sum(x ** k / factorial(k) for k in range(7))
t7 = x ** 7 / factorial(7)
check('App A: e^{3/2} <= series through order 6 + t7/(1 - x/8) < 9/2 (term ratios x/(k+1) <= x/8 for k >= 7)',
      part + t7 / (1 - x / 8) < F(9, 2))
check('App A: (109/15)^4 > 2788, so e^8 > 2788 and q0 = 1/(1+e^8) < 1/2789 < 1/2700',
      F(109, 15) ** 4 > 2788 and F(1, 2789) < F(1, 2700))

# ---- Appendix A, inequality (5): q(s) = 1/(1+e^{8-16s}) <= q0 + (3/2) s on [0,1]
gamma = F(3, 2)
q0_upper = F(1, 2700)
# [0,1/2]: the chord from (0,q0) to (1/2,1/2) has slope 1 - 2 q0, at most 1 < 3/2 since q0 >= 0
check('App A (5) on [0,1/2]: chord slope 1 - 2q0 <= 1 < 3/2 for every q0 in [0, 1/2700]',
      1 - 2 * F(0) <= 1 < gamma and 1 - 2 * q0_upper < gamma)
# q(5/8) = 1/(1+e^{-2}) < 8/9  iff  e^{-2} > 1/8  iff  e^2 < 8
check('App A (5): q(5/8) < 8/9 follows from e^2 < 8 (1/(1 + 1/8) = 8/9)', 1 / (1 + F(1, 8)) == F(8, 9))
# slope at 5/8 is g(e^2), g(x) = 16x/(1+x)^2; g(x) - g(y) = 16 (x-y)(1-xy) / ((1+x)^2 (1+y)^2), so g decreases on (1, inf)
g = lambda t: 16 * t / (1 + t) ** 2
pts = [F(k, 7) for k in range(8, 80)]
check('App A (5): identity g(x)-g(y) = 16(x-y)(1-xy)/((1+x)^2(1+y)^2) on a rational grid',
      all(g(a) - g(b) == 16 * (a - b) * (1 - a * b) / ((1 + a) ** 2 * (1 + b) ** 2) for a in pts[:20] for b in pts[20:40]))
check('App A (5): g decreasing on a grid in (1,11), g(8) = 128/81, g(7) = 7/4',
      all(g(pts[i]) > g(pts[i + 1]) for i in range(len(pts) - 1)) and g(F(8)) == F(128, 81) and g(F(7)) == F(7, 4))
check('App A (5) on [1/2,2/3]: slope >= 128/81 > 3/2, so tangent minus 3s/2 is increasing', F(128, 81) > gamma)
check('App A (5) on [1/2,2/3]: tangent at 2/3 minus 1 is at most 8/9 + (7/4)/24 - 1 = -11/288 < 0',
      F(8, 9) + F(7, 4) / 24 - 1 == F(-11, 288))
check('App A (5) on [2/3,1]: (3/2)(2/3) = 1 >= q', gamma * F(2, 3) == 1)
# floating-point look at the rate bound on a fine grid (not a proof; the proof is the three cases above)
qf = lambda s: 1.0 / (1.0 + exp(8 - 16 * s))
check('App A (5): float look, q(s) <= q(0) + 1.5 s at 10001 grid points',
      all(qf(i / 10000) <= qf(0) + 1.5 * (i / 10000) + 1e-15 for i in range(10001)))

# ---- Appendix A: moments of L
p = lambda r: r * half ** r / 2
check('App A: law P(L_i = r) = r 2^-r / 2 sums to 1', abs(series(p) - 1) < tol)
check('App A: E L_i = 3', abs(series(lambda r: r * p(r)) - 3) < tol)
check('App A: E L_i^2 = 13', abs(series(lambda r: r * r * p(r)) - 13) < tol)
for m in [F(1), F(3, 2), F(2), F(9, 2), F(7)]:
    EN, EN2 = m - 1, 2 * m * m - 3 * m + 1  # N = Y - 1, Y geometric with mean m
    EL2 = 1 + 2 * 3 * EN + (EN * (13 - 9) + EN2 * 9)  # E(1+S)^2 with E S^2 = E N Var L_i + E N^2 (E L_i)^2
    check('App A: E L^2 = 18m^2 - 17m at m = %s' % m, EL2 == 18 * m * m - 17 * m)
    if m > 1:
        qq = 1 / float(m)
        EY = sum(j * qq * (1 - qq) ** (j - 1) for j in range(1, 4000))
        EY2 = sum(j * j * qq * (1 - qq) ** (j - 1) for j in range(1, 4000))
        check('App A: geometric Y at m = %s has E Y = m, E Y^2 = 2m^2 - m (float)' % m,
              abs(EY - float(m)) < 1e-9 and abs(EY2 - float(2 * m * m - m)) < 1e-6)
m = F(9, 2)
check('App A: 18m^2 - 17m = 288 at m = 9/2, increasing for m >= 1 (derivative 36m - 17 > 0)',
      18 * m * m - 17 * m == 288 and 36 * 1 - 17 > 0)
check('App A: 9 * 288 * (1/2700 + 1e-5) < 0.986 < 1', 9 * 288 * (q0_upper + F(1, 10 ** 5)) < F(986, 1000))

print('ALL PASS' if ok else 'SOME FAILED')
