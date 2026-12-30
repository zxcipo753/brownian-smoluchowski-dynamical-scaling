"""Exact finite certificates for the Brownian coagulation estimates.

The analytic identities, compactness and limiting arguments are proved in
the text. This program checks their scalar estimates, without sampling laws
or solving a discretized evolution.
"""
from fractions import Fraction as R
from math import comb, factorial, isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

a = R(1, 3)
moment = R(47, 10)
margin = R(1, 1000)
path_moment = R(17, 4)
form_margin = R(1, 400)
path_margin = R(1, 60)
assert 4 + 2*a*a*(path_moment/2-1) == path_moment < moment
assert 0 < a*a < 1 and path_margin < R(1, 40)
cuts = (R(15, 100), R(28, 100), R(44, 100))
powers = (R(21, 20), R(4, 5), R(5, 8), R(1, 2))
assert powers[0] > powers[1] > powers[2] > powers[3] > a
assert 3 - a - powers[0] > 1
assert (moment - 2)**3 > 4 * moment
assert R(4, 5)**3 > R(1, 2)


def exp_sum(x, n):
    return sum((x**k / factorial(k) for k in range(n+1)), R(0))


def translate(c, left, width):
    """Monomial coefficients of P(left + width*t)."""
    return [width**i * sum(c[j]*comb(j, i)*left**(j-i)
                           for j in range(i, len(c))) for i in range(len(c))]


def positive(c, end, parts, lower=R(0)):
    """Positive Bernstein coefficients on equal subintervals of [0,end]."""
    n = len(c)-1
    width = R(end)/parts
    least = []
    for j in range(parts):
        d = translate(list(map(R, c)), j*width, width)
        coeff = [sum(d[k]*comb(i, k)/comb(n, k) for k in range(i+1))
                 for i in range(n+1)]
        assert coeff[0] == d[0] and coeff[-1] == sum(d)
        assert all(x > lower for x in coeff)
        least.append(min(coeff))
    assert len(least) == parts
    return min(least)


# The n=0 coefficient in the upper fractional integral.
# At power 1/2, e^z-1+13z-6z^2 is bounded below by z times P(z).
P = [R(14), -R(11, 2)] + [R(1, factorial(i)) for i in range(3, 7)]
positive(P, 4, 2, R(19, 100))
assert min(translate(P, R(4), R(1))) > 0

# Q, p are the cut and slope in each of the first three ranges.
# A, B, Z, T, number of Bernstein pieces, certified coefficient floor.
data = (
    (R(1, 10), R(18, 100), R(2), R(12, 5), 1, R(39, 1000)),
    (R(15, 1000), R(17, 100), R(2), R(2), 2, R(34, 10000)),
    (R(1, 1000), R(1, 10), R(5, 2), R(9, 5), 3, R(14, 100000)),
)
assert len(data) == len(cuts) == len(powers)-1 == 3
assert exp_sum(R(3), 9) > 20 and exp_sum(R(2), 6) > 7
assert exp_sum(R(2), 5) + R(2)**6/factorial(6)/(1-R(2, 7)) < 8
for j, (A, B, Z, T, parts, floor) in enumerate(data):
    Q, p = cuts[j], powers[j]
    d = 1-a-p
    assert 2 + d > 0
    if d < 0:
        assert Z == 2 and -d * (1 + R(5, 4)) < 1
    else:
        assert Z <= 3
    x0 = Z/Q
    C = R(1, 20) + max(0, -d)*(R(1, 2)+R(1, 7))
    assert T**3 >= x0
    assert B*(x0 - moment) > A/2 + C*T

    # t^3 times the lower estimate at x=t^3, z=Q*t^3.
    # (2+d)S_9(-z) - z S_10(-z) + d L_m(z),
    # where L_m(z) = sum_{k=0}^m (-z)^k/(k+1)!.
    c = [R(0)]*38
    c[0], c[3], c[6] = A, -A/2-B*moment, B
    for k in range(10):
        c[4+3*k] += (2+d)*(-Q)**k/factorial(k)
    for k in range(11):
        c[7+3*k] -= Q*(-Q)**k/factorial(k)
    for k in range(11 if d < 0 else 10):
        c[4+3*k] += d*(-Q)**k/factorial(k+1)
    positive(c, T, parts, floor)
print("PASS  upper fractional integral: 3 moment bounds and the global tail")

# Reciprocal Gamma(2/3) is below 3/4 by integrating S_11(-t).
b = R(8, 5)
gamma_lower = sum((-1)**k*b**(3*k+2)/(factorial(k)*(k+2*a)) for k in range(12))
assert gamma_lower > R(4, 3)

# 3/25 bounds the positive part of z^(-1/3)(3ze^(-z)/2 - 1 + e^(-z)).
c = [R(3, 25), 0, -R(1, 2), R(3, 25), 0, R(1, 2), R(3, 50)]
positive(c, 1, 3, R(1, 400))
assert R(3, 8)*R(1, 2)*R(3, 25) == R(9, 400)
assert R(3, 8)*R(4, 5) == R(3, 10)

# At q >= 1 use 81 u^2 <= 4(1+u+u^2)^3 on [0,1].
positive([4, 12, -57, 28, 24, 12, 4], 1, 2, R(1, 2))
assert (R(2, 3))**2 < (R(2, 5)*exp_sum(R(2, 3), 3))**3
assert (1-cuts[2])*(1+cuts[2]/2)**3 > 1
assert (R(3, 10)*R(21, 38))**2 * cuts[2]**3 < R(1, 20)**2
assert 2*(1-1/exp_sum(moment, 8))/moment > R(2, 5)
assert R(2, 5)-R(1, 4)-R(3, 8)*R(1, 2)*R(7, 6)*R(2, 5)-R(1, 20) > margin
assert 2*(1-1/exp_sum(moment, 8))/moment > R(41, 100)
assert R(41, 100)-R(1, 4)-R(7, 80)-R(1, 20) > path_margin
print("PASS  derivative remainder: Gamma, pointwise bound and large-q estimate")


def enclosure(x, power):
    """Enclose x**power to width 10^(-10) by integer comparisons."""
    assert 0 <= x <= 1 and power > 0
    m, n = power.numerator, power.denominator
    scale = 10**10
    target = x.numerator**m * scale**n
    factor = x.denominator**m
    lo, hi = 0, scale + 1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**n * factor <= target:
            lo = mid
        else:
            hi = mid
    assert lo**n * factor <= target < hi**n * factor
    return R(lo, scale), R(hi, scale)


# Integral of ((1-v)^(-1/3)-1) times p(qv)*v^(-p(qv)).
# Positive binomial series, with all omitted powers majorized at p=21/20.
binom = [R(1)]
for n in range(1, 193):
    binom.append(binom[-1]*(n-1+a)/n)
assert min(binom) > 0


def J_upper(q, N=64):
    assert 1 <= N < len(binom)
    unweighted = R(1, 2)-sum(binom[n]/(n+1) for n in range(1, N+1))
    assert unweighted > 0
    # Cross-check by telescoping b_n - b_(n+1) = (1-a)*b_n/(n+1).
    assert unweighted == binom[N]*(N+a)/(N+1)/(1-a)
    tail = unweighted * powers[0]*(N+2)/(N+2-powers[0])
    endpoints = [R(0)] + [min(R(1), b/q) for b in cuts if b < q] + [R(1)]
    assert 2 <= len(endpoints) <= 5
    total = tail
    for j in range(len(endpoints)-1):
        l, r = endpoints[j:j+2]
        assert 0 <= l < r <= 1
        p = powers[j]
        lo = enclosure(l, 2-p)[0]
        hi = enclosure(r, 2-p)[1]
        total += sum(binom[n]*p*(r**(n-1)*hi-l**(n-1)*lo)/(n+1-p)
                     for n in range(1, N+1))
    return total


# For q <= 0.15: the minimum of t^3 - (2/5)t^2 is at t=4/15.
assert J_upper(cuts[0]) < R(81, 100)
assert R(3, 10)*(R(1, 2)+R(81, 100)) < R(2, 5)
assert 1 + moment*cuts[0] <= 2
t = R(4, 15)
assert (powers[0]-1)/2 + t**3 - R(2, 5)*t**2 > margin
assert 2/(1 + moment*cuts[0]) >= R(7, 6)
t = R(8, 35)
assert (powers[0]-1)/2 + R(7, 6)*t**3 - R(2, 5)*t**2 > path_margin

grid = tuple(R(k, 100) for k in (15, 20, 28, 33, 44, 46, 50, 60, 76, 100))
caps = tuple(R(k, 1000) for k in (804, 710, 663, 601, 545, 525, 500, 462, 427))
# Last column of the middle-range table, rounded down in millionths.
floors = (10283, 45644, 6417, 20997, 1782, 4816, 5712, 12176, 12839)
assert len(grid) == len(caps)+1 == len(floors)+1 == 10
assert grid[0] == cuts[0] and grid[-1] == 1 and set(cuts) <= set(grid)
gaps = []
for j, cap in enumerate(caps):
    l, r = grid[j:j+2]
    assert l < r and all(not l < b < r for b in cuts)
    p = powers[sum(b <= l for b in cuts)]
    assert J_upper(l) < cap
    twice_F = 2*(1-1/exp_sum(moment*l, 8))/moment
    gap = twice_F - (1-p)/2 - R(9, 400) - R(3, 10)*enclosure(r, 2*a)[1]*cap
    assert gap > margin
    assert gap * 10**6 // 1 == floors[j]
    gaps.append(gap)
assert len(gaps) == 9
tightest = gaps.index(min(gaps))
assert grid[tightest:tightest+2] == (R(44, 100), R(46, 100))
assert R(floors[tightest], 10**6) - margin == R(782, 10**6)
print("PASS  small q and all 9 intervening intervals,"
      f" least middle bound 0.{floors[tightest]:06d} on [0.44,0.46)")

# A second truncation checks the hand bounds independently of the jump table.
hand = (804, 710, 661, 596, 540, 523, 494, 457, 425)
assert len(hand) == len(caps)
for j, bound in enumerate(hand):
    assert J_upper(grid[j], 192) < R(bound, 1000) <= caps[j]
    if j != tightest:
        assert R(floors[j], 10**6) > form_margin
rho = R(595898, 10**6)
assert rho**3 >= grid[tightest+1]**2
assert hand[tightest] == 540
assert R(371712, 10**6)-R(1, 4)-R(9, 400)-R(3, 10)*rho*R(540, 1000) > form_margin
assert R(371712, 10**6) <= 2*(1-1/exp_sum(moment*cuts[2], 8))/moment
for q, gain, rows in ((cuts[0], R(65, 10000), floors[:2]),
                      (cuts[1], R(159, 10000), floors[2:])):
    extra = 2*((1-exp_sum(-path_moment*q, 8))/path_moment
               - (1-exp_sum(-moment*q, 7))/moment)
    assert extra > gain
    assert R(min(rows), 10**6) + gain > path_margin
print("PASS  coercivity margins 1/400 and 1/60 with the respective moment bounds")

# Independent generator check for the atomic pair in Appendix A.
# Each dictionary represents a finite sum of exp(-q*z).


def add_term(poly, z, weight):
    poly[z] = poly.get(z, R(0)) + weight


def multiply(f, g):
    result = {}
    for x, cx in f.items():
        for y, cy in g.items():
            add_term(result, x+y, cx*cy)
    return result


def derivative(poly):
    return {z: -z*c for z, c in poly.items() if z}


def radical_sum(poly, inverse):
    # Enclose sum c_z/sqrt(z) or sum -c_z*z^(5/2).
    lo = hi = R(0)
    scale = 10**32
    for z, c in poly.items():
        assert z >= 0 and (not inverse or z > 0)
        u = isqrt(z.numerator*scale**2 // z.denominator)
        assert u**2 <= z*scale**2 < (u+1)**2
        k = c/z if inverse else -c*z**2
        lo += min(k*u, k*(u+1))/scale
        hi += max(k*u, k*(u+1))/scale
    return lo, hi


s = (1, 2, 3, 10)
x = tuple(R(3*i**3, 1000) for i in s)
eps = R(1, 10**6)
mass1 = (5*eps, R(0), 8*eps, 1-13*eps)
mass2 = (R(0), 13*eps, R(0), 1-13*eps)
for law in (mass1, mass2):
    assert min(law) >= 0 and sum(law) == 1
    assert sum(v/y for v, y in zip(law, x)) < R(34, 100)
    assert sum(v*y for v, y in zip(law, x)) <= 3 < moment
diff = [(u-v)/eps for u, v in zip(mass1, mass2)]
mean = [(u+v)/2 for u, v in zip(mass1, mass2)]
assert sum(diff) == 0 and sum(map(abs, diff)) == 26
assert sum(abs(c)*y for c, y in zip(diff, x)) < 1
E, Xi = {}, {}
for i, y in enumerate(x):
    di = diff[i]/y
    add_term(E, R(0), di)
    add_term(E, y, -di)
    for j, z in enumerate(x):
        K = 2 + R(s[i], s[j]) + R(s[j], s[i])
        assert 4 <= K <= R(121, 10)
        c = di*K*mean[j]/z
        add_term(Xi, R(0), c)
        add_term(Xi, y, -c)
        add_term(Xi, z, -c)
        add_term(Xi, y+z, c)

EE, EX = multiply(E, E), multiply(E, Xi)
for poly in (EE, EX):
    for j in range(3):
        assert sum(c*z**j for z, c in poly.items()) == 0
elo, ehi = radical_sum(EE, False)
clo, chi = radical_sum(EX, False)
assert elo > 0 and chi < 0
assert R(-1598324287, 10**9) < clo/elo <= chi/ehi < R(-1598324285, 10**9)
assert -R(1, 2) - 2*chi/ehi > R(269, 100)
h = derivative(E)
assert h == dict(zip(x, diff))
dlo, dhi = radical_sum(multiply(h, h), True)
xlo, xhi = radical_sum(multiply(h, derivative(Xi)), True)
assert 96 < dlo <= dhi < 97
assert -653 < dlo/2-2*xhi <= dhi/2-2*xlo < -650
assert 2*26*R(121, 10) < 630
assert cuts[2]**39 < (R(39, 20)/8)**20
assert 2*(630+1)*R(1, 8) < 158
assert -9*96 < -653-158 and -650+158 < -5*(97+R(1, 8))
print("PASS  same atomic pair: original relative generator > 2.69, new one in (-9,-5)")
