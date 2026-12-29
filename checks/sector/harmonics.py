# SPDX-License-Identifier: GPL-2.0-or-later
"""Independent local vacuum expansion for the generic sector regression.

Reconstruct a degree-four scalar potential instead of using coefficients
of the expanded field from G4beamline. The longitudinal Taylor variable
is distance along the central trajectory in mm. All lengths are in mm.
"""
from collections import defaultdict
from math import comb, exp

DIPOLE = (.478959, 1.911289, -1.185953, 1.630554, -1.082657, .318111)
QUAD = (.296471, 4.533219, -2.270982, 1.068627, -.036391, .022261)


def enge_series(coeff, d, depth, end):
    """Power series of 1/(1+exp(P((d+end*s)/depth))) at s=0."""
    p = [sum(c*comb(i, j)*(d/depth)**(i-j)*(end/depth)**j
             for i, c in enumerate(coeff) if i >= j) for j in range(4)]
    # E' = P' E, then (1+E) F = 1.
    e = [exp(p[0])]
    f = [1/(1+e[0])]
    for k in range(1, 4):
        e.append(sum(j*p[j]*e[k-j] for j in range(1, k+1))/k)
        f.append(-f[0]*sum(e[j]*f[k-j] for j in range(1, k+1)))
    return f


def vacuum_field(x, y, curvature, normal, skew, d, depth, end, solenoid=0):
    """Return the local (inward, vertical, tangent) components, in tesla.

    h=1+curvature*x. With B=grad V, solve
        h^2 (V_xx+V_yy) + curvature*h V_x + V_ss = 0
    row by row in y. The median-plane data are V_y and V_x.
    """
    v = defaultdict(float)       # coefficients of x^i y^j s^k
    v[0, 0, 1] = solenoid
    for order, b in enumerate(normal):
        profile = enge_series(QUAD if order else DIPOLE, d, depth, end) if depth else (1,)
        for k, f in enumerate(profile):
            scale = f/1000**order
            v[order, 1, k] = b*scale
            if order:
                v[order+1, 0, k] = skew[order]*scale/(order+1)
    h = (1, curvature)
    h2 = (1, 2*curvature, curvature**2)
    for j in range(3):
        for i in range(3-j):
            for k in range(3-j-i):
                yy = (j+1)*(j+2)
                rhs = (k+1)*(k+2)*v[i, j, k+2]
                for power, coeff in enumerate(h2[:i+1]):
                    n = i-power
                    rhs += coeff*(n+1)*(n+2)*v[n+2, j, k]
                    if power:
                        rhs += coeff*yy*v[n, j+2, k]
                for power, coeff in enumerate(h[:i+1]):
                    n = i-power
                    rhs += curvature*coeff*(n+1)*v[n+1, j, k]
                v[i, j+2, k] = -rhs/yy

    bx = by = bs = 0
    for i in range(4):
        for j in range(4-i):
            monomial = x**i*y**j
            bx += monomial*(i+1)*v[i+1, j, 0]
            by += monomial*(j+1)*v[i, j+1, 0]
            bs += monomial*sum((-curvature)**n*v[i-n, j, 1] for n in range(i+1))
    return bx, by, bs
