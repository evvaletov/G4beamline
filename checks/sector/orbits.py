#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Hard-edge orbits for tests 047 and 105, independent of the tracking code."""
from math import asin, atan2, cos, hypot, radians, sin, tan

C = 299.792458                  # mm/ns
MASS = 105.6583755              # positive muon, MeV/c^2
K = .299792458                  # p [MeV/c] / (B [T] * rho [mm])


def arc(x, psi, rho, radius, theta):
    """Intersect the particle circle with the normal exit plane.

    x and psi are measured from the design curve along the horizontal
    normal and towards +x, respectively, in the local entrance/exit frame.
    rho is the unsigned radius in the bending plane. Return the new x,
    inclination and projected path length for the downstream intersection.
    """
    sign = 1 if theta > 0 else -1
    c, s = cos(theta), sin(theta)
    # Centre of particle circle minus centre of reference circle.
    u = x+sign*(rho*cos(psi)-radius)
    v = -sign*rho*sin(psi)
    out = asin(-sign*(u*s+v*c)/rho)
    distance = sign*rho*(theta+out-psi)
    if distance <= 0:
        raise ValueError('No downstream arc')
    return u*c-v*s + sign*(radius-rho*cos(out)), out, distance


def six_bends(px, py):
    """Test 047. The reference muon has rho=500 mm in all six magnets."""
    p = hypot(px, 200)
    psi = atan2(px, 200)
    a, radius = radians(75), 500
    rho = radius*p/200
    x = length = z = 0
    for start, theta in [(2000, a), (4000, -a), (6000, a)]:
        x += (start-z)*tan(psi)
        length += (start-z)/cos(psi)
        for _ in range(2):
            x, psi, ds = arc(x, psi, rho, radius, theta)
            length += ds
        z = start+2*radius*a
    x += (8999.5-z)*tan(psi)
    length += (8999.5-z)/cos(psi)
    time = .375+length*hypot(p, py, MASS)/(C*p)
    return x, length*py/p, 8999.5, p*sin(psi), py, p*cos(psi), time


def single_bend():
    """Test 105. One hit in reference, centreline and global coordinates.

    The final detector face is 0.1 mm farther on than the three z-planes.
    """
    radius, a, p, by = 1000, radians(45), 200, -.6
    x, psi, length = arc(0, 0, p/(K*abs(by)), radius, a)
    drift = 1500-100-radius*a
    x += drift*tan(psi)
    s = 100+length+drift/cos(psi)
    inv_v = hypot(p, MASS)/(p*C)
    px, pz = p*sin(psi), p*cos(psi)
    yield 0, 0, s, 0, 0, p, s*inv_v
    yield x, 0, 1500, px, 0, pz, s*inv_v
    yield (radius*(1-cos(a))+drift*sin(a)+x*cos(a), 0,
           100+radius*sin(a)+drift*cos(a)-x*sin(a),
           p*sin(a+psi), 0, p*cos(a+psi), s*inv_v)
    yield x+.1*tan(psi), 0, 1500.1, px, 0, pz, (s+.1/cos(psi))*inv_v


if __name__ == '__main__':
    print('Test 047, x y z Px Py Pz t')
    for px, py in [(0, 0), (5, 0), (0, 5), (5, 5), (-5, 0),
                   (0, -5), (-5, -5), (-5, 5), (5, -5)]:
        print(*(f'{v:.8f}' for v in six_bends(px, py)))
    print('Test 105, x y z Px Py Pz t')
    for row in single_bend():
        print(*(f'{v:.8f}' for v in row))
