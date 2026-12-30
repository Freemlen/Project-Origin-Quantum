"""One-bit achievability calculation. See doi:10.5281/zenodo.25775413.

For rho = 1-epsilon, communicate the index of the larger of two absolute
Gaussian projections. The error integral uses tau^2=(1-rho^2)/rho^2.
Conditioning two noisy signs on their common normal gives the same
integral, with correlation tau^2/(1+tau^2). Their sign correlation is
2 asin(1-rho^2)/pi. Symmetry gives half of that for the error R.
This is a numerical consistency check, not the converse proof.
"""
from math import asin, erf, exp, fsum, pi, sqrt


def quadrature(eps):
    rho = 1 - eps
    tau = sqrt(eps*(2-eps)) / rho
    step = 10 / 20000
    return step * fsum(exp(-x*x/2) * erf(tau*x/sqrt(2))**2
                       for x in ((i+.5)*step for i in range(20000))) / sqrt(2*pi)


if __name__ == "__main__":
    for epsilon in (.5, .1, .01, .001, 1e-5, 1e-7):
        error = quadrature(epsilon)
        closed = asin(epsilon*(2-epsilon)) / pi
        if abs(error-closed) > 1e-12*closed:
            raise ArithmeticError((epsilon, error, closed))
        print(f"epsilon={epsilon:g}   R={error:.12g}   4R/epsilon={4*error/epsilon:.10f}")
    # As epsilon tends to zero, asin(epsilon*(2-epsilon))/epsilon tends to 2.
    if abs(4*error/epsilon - 8/pi) > 2e-7:
        raise ArithmeticError("Last sample outside tolerance")
    print(f"PASS   8/pi = {8/pi:.10f}   pi/4 = {pi/4:.10f}")
