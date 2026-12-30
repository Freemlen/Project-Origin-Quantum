"""Selected numerical steps in v4, doi:10.5281/zenodo.25777314.

Check Lemma 2, the interval arithmetic in section 7.1, the constants
and the 600-dimensional construction. No matrix needs to be allocated.
The analytic estimates and the construction of the protocol in sections
10-14 are assumptions here. A decimal display is never used for a test.
"""
from fractions import Fraction as F
from math import isqrt, pi, asinh, sqrt


def check(ok):
    if not ok:
        raise ArithmeticError("v4 check failed")


def coefficients(f):
    """Newton interpolation on 0,...,8. The input has degree at most eight."""
    y = [f(F(i)) for i in range(9)]
    result, basis = [F(0)]*9, [F(1)]
    for k in range(9):
        for i, b in enumerate(basis):
            result[i] += y[0]*b
        y = [v-u for u, v in zip(y, y[1:])]
        basis = [(a-k*b)/(k+1) for a,b in zip([F(0)]+basis, basis+[F(0)])]
    return result


def lemma_two():
    rows = [('0.12','1.30','1.4','.347','.970','.53','2.01','.10'),
            ('0.13','1.30','2',  '.361','.968','.68','.97','.31'),
            ('0.15','1.38','2',  '.388','.962','1.61','.86','.40'),
            ('0.19','1.55','2',  '.436','.952','1.07','.69','.62')]
    losses = []
    left = F(0)
    for row in rows:
        r,h,k,t,u,m1,m2,m3 = map(F,row)
        check(t*t >= r and u*u >= 1-r/2)
        check((h+k/2)*r < F(1,2) and 2*(h-1)-r*(h+k/2)**2/2 > 0)

        def polynomial(z):
            s = h+k*z*z
            return (2-r*s)**2/2*(2*(s-1)+2*z*z-r*s*s/2)-((2-3*z*z)*t+2*z*u)**2

        a,b,c,d,e,f,g,j,l = coefficients(polynomial)
        check(f == j == 0 and c > 0 and e < 0 and l < 0)
        check(4*a*c-b*b > m1 and d+3*e/4 > m2 and g+l/2 > m3)
        if left:
            check(k == 2)
            losses.append(1+h-h*h*left+F(9,100)/left)
        else:
            check(F(71,50)*k <= 2)
            losses.append(1+F(71,50)*h)
        left = r
    losses.append(1+F(34,100)/left)
    check(max(losses) == F(3559,1250))
    return 1/max(losses)


def atan_bounds(q):
    # Alternating series at 1/q, ending on a negative term.
    lo = sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(24))
    return lo, lo + F(1,49*q**49)


def bounds():
    a,b = atan_bounds(5)
    c,d = atan_bounds(239)
    pl,pu = 16*a-4*d,16*b-4*c
    check(F('3.141592') < pl < pu < F(355,113))
    check(F(2,5)*pu-F(7,6) < F(9,100))
    lam = lemma_two()
    factor = 2*(1-lam/12)
    check(factor == F(20729,10677))
    size = 10**30
    r = F(isqrt(2*size**2),size)
    u = factor*(r+F(1,size))/pl
    score = 1-(1+lam)*(F(2,2399)+F(600,10**8))
    check(score == F(1198139053,1199500000))
    check(u/score < F('0.87496') < F(7,8))
    # atanh(1/sqrt(3)) = asinh(1/sqrt(2)), positive Taylor terms.
    s = F(isqrt(3*size**2)+1,size)
    lo = 4*sum(F(1,3**i*(2*i+1)) for i in range(32))/s/pu+F(1,10**13)
    check(lo > F('0.8384014') and u < F('0.8739654'))
    print('lambda =',lam,'  B >=',score)
    print('L ~',4*asinh(1/sqrt(2))/pi+1e-13,'  U ~',float(factor)*sqrt(2)/pi)
    print('PASS   finite ratio < 0.87496 < 7/8')


if __name__ == "__main__":
    bounds()
