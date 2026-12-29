"""Exact tests of the stopping formula, the witness coefficients and the finite trace grid.
Run with Python 3.10 or later. No dependencies or downloads.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, log, pi, e, isqrt, prod


def tuples(k, total):
    if k == 1:
        yield (total,)
    else:
        for a in range(total+1):
            for tail in tuples(k-1, total-a):
                yield (a,) + tail


def stopping():
    cases = 0
    for k in range(1,7):
        for J in range(7):
            for seed in range(5):
                h = [(seed+5*i)%3 != 0 for i in range(k)]
                F = [[(j*i+seed+i+3*j)%7-2 for j in range(J+1)] for i in range(k)]
                g = [[x-(F[i][j-1] if j else 0) for j,x in enumerate(row)] for i,row in enumerate(F)]
                retained = sum(prod(g[i][a] for i,a in enumerate(t)) for s in range(J+1) for t in tuples(k,s))
                omitted = 0
                for r in range(k):
                    for t in tuples(r+1,J):
                        omitted += prod(g[i][t[i]] for i in range(r))*(h[r]-F[r][t[r]])*prod(h[r+1:])
                assert retained+omitted == prod(h)
                cases += 1
            assert len(list(tuples(k,J))) == comb(J+k-1,k-1)
    print('Exact stopping identities:', cases)


def coefficients():
    # Integrate 2 sin(n t) sin(m t) over [0, pi/2] for odd n, even m.
    def primitive(r):
        return Q(1 if r%4==1 else -1,r)
    for M in (2,4,10,100,1000):
        masses = []
        for m in range(2,2*M+1,2):
            # pi times b_m for the positive sign weight.
            raw = sum(primitive(m-n)-primitive(m+n) for n in (1,3))
            assert raw == Q(16*m*(-1)**(m//2),(m*m-1)*(m*m-9))
            masses.append(abs(m*raw))
        # Explicit rational residual from the two telescoping series.
        tail1 = Q(1,2*(2*M+1))
        tail3 = sum(Q(1,6*(2*M+u)) for u in (-1,1,3))
        assert sum(masses)+2*(9*tail3-tail1) == Q(128,15)
    pieces = [(Q(1,2),Q(3,4),1),(Q(3,4),Q(1),Q(-5,7))]
    assert sum(c*(b*b-a*a) for a,b,c in pieces)==0
    assert sum(c*(b-a) for a,b,c in pieces)==Q(1,14)
    print('Exact sign coefficients, tails and two wavelet moments passed.')


def trace_grid():
    primes = 0
    for p in range(5,500,2):
        if any(p%r==0 for r in range(3,isqrt(p)+1,2)):
            continue
        chi = [-1]*p
        for x in range(1,p):
            chi[x*x%p] = 1
        chi[0] = 0
        u = [chi[x]*chi[x-1] for x in range(p)]
        tr = [-sum(v*chi[x-t] for x,v in enumerate(u)) for t in range(2,p)]
        expected = {a for a in range(-isqrt(4*p),isqrt(4*p)+1) if (p+1-a)%4==0}
        assert set(tr) == expected, (p,set(tr)^expected)
        primes += 1
    print('Trace grids including zero when admissible:',primes,'primes')


def constants():
    # Floating point display only. Proof uses explicit inequalities.
    A=4+256/(15*pi)
    print('Sign base and threshold:',A,1/(2*log(A)))
    print('Relative loss coefficient:',log(22*e*(1+0.37*32))/32)
    assert log(22*e*(1+0.37*32))/32 < .208
    assert 48/(256*log(2)**.5) < .25
    assert 2*e**.45/16 < 1


if __name__=='__main__':
    stopping()
    coefficients()
    trace_grid()
    constants()

