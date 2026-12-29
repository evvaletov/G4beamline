#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Integrate the through-bend median-plane orbits independently of Geant4."""
import argparse
import csv
from math import atan2, cos, exp, hypot, radians, sin
from pathlib import Path

from scipy.integrate import solve_ivp

P = 299.792458
R = 1000.


def enge(distance):
    """Standard G4beamline dipole polynomial."""
    w = distance/80
    if w < -4:
        return 1.
    if distance > 192:  # first 8 mm increment with f < 1e-4
        return 0.
    p = .478959 + 1.911289*w - 1.185953*w**2 + 1.630554*w**3
    return 1/(1+exp(p - 1.082657*w**4 + .318111*w**5))


def trajectory(angle, max_step, version='revised', samples=None):
    """Return x, Px at a plane orthogonal to the exit tangent, 100 mm beyond it."""
    sign = 1 if angle > 0 else -1
    a = radians(abs(angle))
    c, s = cos(a), sin(a)

    def lorentz(length, state):
        x, z, psi = state
        u, v = R-sign*x, z-1000
        phi = atan2(v, u)
        # Only the design-side trajectory in vacuum is considered.
        # Below are the effective fields encountered by that trajectory,
        # derived in polar coordinates, away from the other sector.
        if phi < 0:
            d, r = -v, u
            # The 2023 restriction also excludes the entrance fringe
            # of a negative bend.
            if version == '2023' and sign < 0:
                d = float('inf')
        elif phi > a:
            d, r = v*c-u*s, u*c+v*s
            # Crossing u=0 changes the branch of atan(v/u) at 90 deg.
            if version != 'revised' and abs(angle) == 90:
                d = float('inf')
        else:
            d, r = -R*min(phi, a-phi), hypot(u, v)
            if version != 'revised' and sign < 0 and phi > a/2:
                d = R*(phi+a)
        in_bore = 900 <= r <= 1100
        if version == 'revised' and not in_bore:
            raise ValueError('The independent design orbit left the radial aperture')
        # In the median plane By = -sign*f tesla. For a proton dpsi/dl = -By/R.
        return sin(psi), cos(psi), sign*enge(d)/R if in_bore else 0.

    def plane(length, state):
        x, z, _ = state
        return (z-1000)*c-(R-sign*x)*s-100

    plane.terminal = True
    sol = solve_ivp(lorentz, (0, 1200+R*a), (0, 500, 0), method='DOP853',
                    events=plane, atol=2e-13, rtol=2e-12, max_step=max_step)
    if not sol.success or len(sol.t_events[0]) != 1:
        raise ValueError('No unique crossing')
    if samples is not None:
        samples.extend(zip(sol.y[0], sol.y[1]))
    x, z, psi = sol.y_events[0][0]
    return c*(x-sign*R*(1-c))-sign*s*(z-1000-R*s), P*sin(psi-sign*a)


def check(path):
    with path.open() as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError('No survey data')
    for row in rows:
        angle, fringe = int(row['angle_deg']), int(row['fringe'])
        if int(row['hits']) != 1:
            raise ValueError(f'Expected one detector crossing for {angle}, fringe={fringe}')
        x, px = float(row['x_mm']), float(row['Px_MeVc'])
        if fringe:
            u, v = trajectory(angle, 4.)
            xr, pr = trajectory(angle, 1.)
            if abs(xr-u) > 2e-6 or abs(pr-v) > 2e-6:
                raise ValueError('Reference integration needs refinement')
        else:
            xr, pr = 0., 0.
        print(f'{angle:3} {fringe} {xr:12.7f} {pr:12.7f} {x-xr:+.9f} {px-pr:+.9f}')
        if not (abs(x-xr) <= .001 and abs(px-pr) <= .001):
            raise ValueError('Check the survey step (0.1 mm) and detector coordinates')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('survey', type=Path, help='survey.csv from survey.py at the default step')
    check(p.parse_args().survey)
