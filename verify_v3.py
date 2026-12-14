"""Rational checks for Hemisphere rigidity, version 3. Python 3.9+.
Run with python verify_v3.py. Standard library only.
The paper proves the analytic estimates. This script checks their finite arithmetic.
"""
from fractions import Fraction as Q
from math import factorial
from collections import defaultdict

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def solve(rows, rhs):
    """Solve a nonsingular rational system by elimination."""
    a = [list(map(Q,row))+[Q(y)] for row,y in zip(rows,rhs)]
    n = len(a)
    for k in range(n):
        j = next(i for i in range(k,n) if a[i][k])
        a[k],a[j] = a[j],a[k]
        pivot = a[k][k]
        a[k] = [v/pivot for v in a[k]]
        for i in range(n):
            if i != k and a[i][k]:
                b = a[i][k]
                a[i] = [x-b*y for x,y in zip(a[i],a[k])]
    return [r[-1] for r in a]


def cubic_checks():
    """Check the strip expansion in Lemma 10.3 by formal Fourier multiplication."""
    # Each key (p, q, m) denotes a**p * c**q * exp(i*m*phi).
    # Truncate only after the full coefficient of degree six has been kept.
    powers = [{(0, 0, 0): Q(1)}]
    for _ in range(6):
        new = defaultdict(Q)
        for (p, q, m), coeff in powers[-1].items():
            for degree, c_power, freq in ((1, 0, 3), (3, 1, 9)):
                if p + degree <= 6:
                    for sign in (-1, 1):
                        key = (p + degree, q + c_power, m + sign * freq)
                        new[key] += coeff / 2
        powers.append(new)

    def contour_sum(j, m):
        # Sum of matching-parity contour multipliers through j in (D.1).
        m = abs(m)
        assert 1 <= j <= 3 and (j - m) % 2 == 0
        if j == 2:
            return -m * (-1)**(m // 2)
        first = (-1)**(m // 2)
        return first if j == 1 else first * (1 + Q(1 - m*m, 2))

    dipole, strips, cross = defaultdict(Q), defaultdict(Q), defaultdict(Q)
    b = Q(1)
    for n in range(4):
        if n > 1:
            b *= -Q(2*n - 2, 2*n - 1)
        for (p, q, m), v in powers[2*n].items():
            if m == 0:
                dipole[p, q] += (-1)**n * v
                if n:
                    strips[p, q] -= 2 * (b + Q((-1)**n, 2*n)) * v
        for i in range(1, 2*n):
            j = 2*n - i
            for (p, q, m), v in powers[i].items():
                for (r, t, k), w in powers[j].items():
                    if p + r <= 6 and m + k == 0:
                        weight = contour_sum(min(i, j), m)
                        cross[p+r, q+t] += Q((-1)**(n-1+j), i*j) * weight * v*w

    def nonzero(poly):
        return {k: v for k, v in poly.items() if v}

    assert nonzero(strips) == {
        (2, 0): -Q(1, 2), (4, 0): Q(5, 16), (6, 0): -Q(11, 48),
        (6, 1): Q(5, 12), (6, 2): -Q(1, 2)}
    assert nonzero(cross) == {
        (2, 0): Q(1, 2), (4, 0): -Q(7, 16), (6, 0): Q(17, 48),
        (6, 1): -Q(11, 12), (6, 2): -Q(1, 2)}
    assert nonzero(dipole) == {
        (0, 0): 1, (2, 0): -Q(1, 2), (4, 0): Q(3, 8),
        (6, 0): -Q(5, 16), (6, 1): Q(1, 2), (6, 2): -Q(1, 2)}

    # Extract the coefficients of s, s^2 in X_* and s^2, s^3 in B - log 2.
    x1 = -dipole[2, 0]
    x2 = -dipole[4, 0] - dipole[2, 0]**2 / 2
    assert (x1, x2) == (Q(1, 2), -Q(1, 2))
    score = {k: strips[k] + cross[k] for k in set(strips) | set(cross)}
    assert nonzero(score) == {
        (4, 0): -Q(1, 8), (6, 0): Q(1, 8), (6, 1): -Q(1, 2), (6, 2): -1}
    c = -score[6, 1] / (2 * score[6, 2])
    assert c == -Q(1, 4) and score[6, 2] < 0
    b3 = sum(score[6, j] * c**j for j in range(3))
    # At s = 2*beta, the score is B - log 2 + beta * X_*.
    beta2 = 4 * score[4, 0] + 2 * x1
    beta3 = 8 * b3 + 4 * x2
    assert (beta2, beta3) == (Q(1, 2), -Q(1, 2))
    # Compare the expansion of (beta + beta^2/2)^2 / (2*(1+2*beta)).
    assert 2 * beta2 == 1 and 2 * beta3 + 4 * beta2 == 1
    # Multiply by (1 + epsilon) and substitute beta = 3*epsilon/(2*(1+epsilon)).
    eps2 = Q(3, 2)**2 * beta2
    eps3 = Q(3, 2)**3 * beta3 - eps2
    assert (eps2, eps3) == (Q(9, 8), -Q(45, 16))
    print("Ninth-frequency coefficient:", c)
    print("Excess coefficients in epsilon:", eps2, eps3)


def exp_bounds(t):
    assert 0<t<2
    lo = sum(t**i/factorial(i) for i in range(30))
    return lo,lo+t**30/factorial(30)/(1-t/31)


loglo,loghi = Q(".6931471805599453"),Q(".6931471805599454")
assert exp_bounds(loglo)[1]<2<exp_bounds(loghi)[0]


def tilt_checks():
    """Check rational comparisons in Sections 9, 11, 13 and Appendix B."""
    lam,k,A,C = map(Q,(".030",".006",".052",".276"))
    S = lam+2*k
    assert S==Q(".042")
    assert Q(1,4)+11*S/18<C and 20/(12*(1-2*S))<2
    assert 2+4*S/(3*(1-S/2))<Q("2.1")
    assert S-S*S-Q("1.05")*Q(".04")**2*S**2>Q(".0402")
    a = Q(".037")
    b = a-a*a/2
    eps = 2*b/(3-2*b)
    assert (1+eps)*(loghi+a*a/2)-3*eps/4<Q(".692438088")
    assert Q(63,4)+Q(105,8)**2/(4*Q(175,8))<Q("17.72")
    assert Q(32,35)*(Q("17.72")+Q(7,4))<18<20*Q(23,24)**2
    assert 2*Q(1,24)*Q(23,24)>Q(".075")
    J = 4*k*(lam+k)
    B = S-C*J-2*k*Q(".026")-Q("1.05")*J*A*A-48*(lam**3*k+S*S*k*k)
    beta,K = Q(".04"),Q(".00077768")
    assert B>Q(".0414")
    star = Q(".038445")
    def R(x,branch):
        a = A if branch==2 else Q(".031")+x/4
        r = 1-2*x
        E = 5*x*x if branch==0 else 4*x
        F = a*x-a*a*(1-2*lam*r+Q("2.1")*lam**2*r+E/4)/2
        F -= C*lam**2*r*(1-r)+2*lam**4
        return F-beta*x+K
    def taylor(branch,center,degree):
        # Polynomial of the indicated degree. Interpolation is exact.
        p = solve([[Q(i)**j for j in range(degree+1)] for i in range(degree+1)],
                  [R(center+i,branch) for i in range(degree+1)])
        assert sum(c*Q(-1)**j for j,c in enumerate(p))==R(center-1,branch)
        return p
    p = taylor(0,star,4)
    assert p[0]>Q("3e-9") and abs(p[1])<Q("1e-6")
    assert p[2]>Q(".217") and abs(p[3])<Q(".020") and abs(p[4])<Q(".040")
    assert Q(".217")-Q(".020")*Q(".04")-Q(".04")**3>Q(".216")
    assert 4*Q(".216")*Q("3e-9")>Q("1e-6")**2
    p = taylor(1,Q(".075"),3)
    assert all(x>Q(y) for x,y in zip(p,[".0002",".014",".204","-.035"]))
    p = taylor(2,Q(".084"),2)
    assert p[0]>Q(".00034") and p[1]>Q(".010") and p[2]>=0
    upper = (Q(3,2)*(loghi+K)-Q(3,4)*beta)/(Q(3,2)-beta)
    assert upper==Q(10108872908399181,14600000000000000)
    assert upper<Q(".692388556") and 1/Q(".692388556")>Q("1.44427574")
    assert (1-2*Q("1e-6"))/Q(".692388556")>Q("1.44427")
    assert 2*beta/(3-2*beta)==Q(2,73)
    print("Affine upper comparison",upper)


def obstruction(single=False):
    """Enclose the scores from Section 12 by the degree-40 series of Appendix D."""
    # Fourier coefficients of powers of D*h, both positive and negative indices.
    D = 2000000
    wave = {-9:-5700,-3:288207,3:288207,9:-5700}
    if single:
        wave = {-3:300000,3:300000}
    N = 40
    P = [{0:1}]
    for j in range(2*N):
        tmp = defaultdict(int)
        for i,x in P[-1].items():
            for k,y in wave.items():
                tmp[i+k] += x*y
        P.append(dict(tmp))
    assert sum(map(abs,wave.values()))<Q(".301" if single else ".294")*D
    def cosh_upper(t):
        lo,hi = exp_bounds(t)
        return (hi+1/lo)/2
    assert (Q(".288207")*cosh_upper(Q(".6"))+
            Q(".0057")*cosh_upper(Q("1.8")))<Q(".36")
    assert Q(".3")*cosh_upper(Q(".6"))<Q(".36")
    assert 3*Q(".36")**2<Q(".395")
    assert Q("1.4")*Q(".395")/(Q(".605")**2*Q(".005"))<400
    # Accumulate real contour moments of sec^j at each matching frequency.
    table = [dict() for _ in range(N+1)]
    for i in range(9*N+1):
        term = (-1)**(i//2)*(1 if i%2 else -i)
        acc = 0
        for j in range(1 if i%2 else 2,N+1,2):
            acc += term
            table[j][i] = acc
            term,rem = divmod(term*(j*j-i*i),j*(j+1))
            assert rem==0
    logapprox = sum(Q(2,3**j*j) for j in range(1,70,2))
    strip = cross = Q(0)
    dip = b = Q(1)
    for n in range(1,N+1):
        if n>1:
            b *= -Q(2*n-2,2*n-1)
        avg = Q(P[2*n].get(0,0),D**(2*n))
        dip += (-1)**n*avg
        strip += (b+Q((-1)**n,2*n))*avg
        for a in range(1,2*n):
            r = 2*n-a
            C = table[min(a,r)]
            data = sum(x*P[r][-i]*C[abs(i)] for i,x in P[a].items() if -i in P[r])
            cross += Q((-1)**(n-1+r)*data,a*r*D**(2*n))
    B = logapprox-2*strip+cross
    err = Q(1000,2*3**N)+Q(3,3**71)
    assert err<Q("4.2e-17")
    if single:
        assert Q(".69222170945")<B-err<B+err<Q(".69222170946")
        assert Q(21,20)*Q(".69222170945")-Q(75,109*20)>Q(".692388556")
        print("Third harmonic alone: B in (.69222170945, .69222170946)")
        return
    assert Q(".69237741109260")<B-err<B+err<Q(".69237741109262")
    diperr = Q(".294")**(2*N+2)
    assert Q(".69237731597045")<Q(3,4)*(dip-diperr)**2
    assert Q(3,4)*(dip+diperr)**2<Q(".69237731597048")
    assert loglo+Q(".013")*(loglo-Q(3,4))>Q(".692388556")
    assert Q("1.013")*Q(".69237741109260")-Q(".013")*Q(".69237731597048")>Q(".692377412")
    print("Two-frequency pair: B in (.69237741109260, .69237741109262)")
    print("                   c1 in (.69237731597045, .69237731597048)")


if __name__=="__main__":
    cubic_checks()
    tilt_checks()
    obstruction()
    obstruction(single=True)
    print("Affine minimum in (.692377412, .692388556)")
    print("All rational checks passed.")
