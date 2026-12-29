#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Independent median-plane, vertical-aperture and through-bend checks (NumPy)."""
import argparse
import csv
import math
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import launch, values
from study import P, XS, ZS, YS

ANGLES = (30, -30, 60, -60, 90, -90)
BEND = """param histoFile="" maxStep={step} worldMaterial=Vacuum
param minStep=1e-5 deltaOneStep=1e-6 deltaIntersection=1e-6 epsMin=1e-9 epsMax=1e-7
physics FTFP_BERT doStochastics=0
beam ascii filename=track.txt
genericsectorbend M angle={angle} fieldCenterRadius=1000 fieldInnerRadius=900 \\
 fieldOuterRadius=1100 fieldHeight=80 ironInnerRadius=850 ironOuterRadius=1150 \\
 ironHeight=140 DipoleField={by} fringe={fringe}
place M z=1000
box marker height=1 width=1 length=1 material=Vacuum
place marker x=2500 y=300 z=2500
virtualdetector D width=400 height=200 length=1 format=ascii coordinates=global filename=det.txt
place D rotation=Y{angle} x={x} z={z}
probefield inputFile=points.txt outputFile=fields.txt
"""


def grid(sign):
    y, z, x = np.meshgrid(YS, ZS, XS, indexing='ij')
    return np.column_stack([sign*x.ravel(), y.ravel(), z.ravel()])


def target(points, angle, fringe):
    """Use the polar angle of the point for the arc and project on each tangent."""
    x, y, z = points.T
    sign = np.sign(angle)
    a = np.deg2rad(abs(angle))
    u, v = 1000-sign*x, z-1000
    phi = np.arctan2(v, u)
    rho = np.hypot(v, u)
    body = (0 <= phi) & (phi <= a) & (900 <= rho) & (rho <= 1100)
    if not fringe:
        return -sign*(body & (phi < a) & (abs(y) <= 40)).astype(float)
    # The specified Enge argument measures arc length to the nearer end
    # inside the magnet, and distance from the pole face on either tangent.
    s = np.full(len(x), np.inf)
    s[body] = -1000*np.minimum(phi[body], a-phi[body])
    front = (v < 0) & (900 <= u) & (u <= 1100)
    s[front] = -v[front]
    radial = u*np.cos(a)+v*np.sin(a)
    along = v*np.cos(a)-u*np.sin(a)
    back = (along > 0) & (900 <= radial) & (radial <= 1100)
    s[back] = along[back]
    s[abs(y) > 40] = np.inf  # only the exterior plane at y = 41
    t = np.clip(s/80, -4, 4)
    poly = np.polynomial.polynomial.polyval(t,
             [.478959, 1.911289, -1.185953, 1.630554, -1.082657, .318111])
    return -sign*np.where(s > 192+1e-10, 0., np.where(s < -320, 1., 1/(1+np.exp(poly))))


def detector(angle):
    sign = np.sign(angle)
    a = math.radians(abs(angle))
    # The detector entrance is 100 mm along the outgoing tangent.
    x = sign*(1000*(1-math.cos(a))+100.5*math.sin(a))
    z = 1000+1000*math.sin(a)+100.5*math.cos(a)
    return x, z


def prepare(folder, angle, fringe, step):
    x, z = detector(angle)
    header = '#BLTrackFile Check\n#x y z Px Py Pz t PDGid EventID TrackID ParentID Weight\n'
    (folder/'track.txt').write_text(header+f'0 0 500 0 0 {P} 0 2212 1 1 0 1\n')
    return BEND.format(angle=angle, by=-np.sign(angle), fringe=fringe, step=step, x=x, z=z)


def measure(output, angle, fringe, step):
    folder = output/f'a{angle}_f{fringe}'
    folder.mkdir()
    sign = np.sign(angle)
    a = math.radians(abs(angle))
    x, z = detector(angle)
    (folder/'survey.in').write_text(prepare(folder, angle, fringe, step))
    points = grid(sign)
    np.savetxt(folder/'points.txt', points, fmt='%d')
    log = launch(folder, 'survey.in')
    if 'Total geometry errors = 0' not in log:
        raise ValueError(f'Geometry error in {folder}')
    rows = np.loadtxt(folder/'fields.txt')
    if not np.array_equal(rows[:, :3], points) or not np.isfinite(rows).all():
        raise ValueError(f'Invalid field records in {folder}')
    expected = np.zeros_like(rows[:, 4:])
    expected[:, 1] = target(points, angle, fringe)
    mismatch = np.max(abs(rows[:, 4:] - expected), axis=1)
    # Cut at the same physical extent (2.4 gap heights) in the independent
    # model. Check all six components at the resolution of probefield.
    bad = mismatch > .51e-6
    inside = points[:, 1] == 0
    nonzero = rows[:, 5] != 0
    # Project the independently recorded global hit. A global coordinate
    # around 2 m is rounded to 0.01 mm by the six-digit ASCII format.
    # Rerun the same orbit with the detector's own axes to resolve small
    # offsets and check the two descriptions against the rounding bound.
    world = values(folder/'det.txt')
    deck = (folder/'survey.in').read_text().split('probefield')[0]
    deck = deck.replace('global filename=det.txt', 'local filename=local.txt')
    (folder/'local.in').write_text(deck)
    launch(folder, 'local.in')
    det = values(folder/'local.txt')
    if len(det) != len(world):
        raise ValueError(f'Different detector counts in {folder}')
    if len(det) == 1:
        X, Y, Z, PX, PY, PZ = world[0][:6]
        xd, yd, zd, px, py, pz = det[0][:6]
        if not all(map(math.isfinite, world[0]+det[0])):
            raise ValueError(f'Non-finite trajectory in {folder}')
        c, s = math.cos(a), sign*math.sin(a)
        xg, zg = c*(X-x)-s*(Z-z), s*(X-x)+c*(Z-z)
        pxg, pzg = c*PX-s*PZ, s*PX+c*PZ
        if (max(abs(xg-xd), abs(zg-zd)) > .008 or abs(zd+.5) > .00001 or
                max(abs(pxg-px), abs(pzg-pz)) > .0013 or
                max(abs(yd), abs(py), abs(Y), abs(PY)) > .001):
            raise ValueError(f'Inconsistent detector frames in {folder}: {world}, {det}')
    else:
        xd = px = pz = xg = pxg = float('nan')
    return [angle, fringe, int(inside.sum()), int((bad & inside).sum()),
            int((bad & ~inside).sum()), round(mismatch[inside].max(), 9),
            round(mismatch[~inside].max(), 9), len(det), xd, px, pz,
            int((nonzero & inside).sum()), int((nonzero & ~inside).sum()), xg, pxg]


def run(output, angles, step, report):
    output.mkdir(parents=True, exist_ok=False)
    failed = False
    with (output/'survey.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(('angle_deg', 'fringe', 'points_per_plane', 'bad_y0', 'bad_y41',
                         'max_diff_y0_T', 'max_diff_y41_T', 'hits', 'x_mm', 'Px_MeVc', 'Pz_MeVc',
                         'nonzero_By_y0', 'nonzero_By_y41', 'x_projected_mm', 'Px_projected_MeVc'))
        for angle in angles:
            for fringe in (0, 1):
                row = measure(output, angle, fringe, step)
                print(*row, flush=True)
                writer.writerow(row)
                f.flush()
                failed |= bool(row[3] or row[4] or row[7] != 1)
                if not fringe:
                    # Position and transverse momentum tolerances scale with
                    # the step across the two abrupt field transitions.
                    failed |= abs(row[8]) > step or abs(row[9]) > .65*step
                    failed |= abs(row[10]-P) > .01
    if failed and not report:
        raise ValueError('Sector field or orbit differs from the analytic reference')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output', type=Path)
    p.add_argument('--step', type=float, default=.1)
    p.add_argument('--angles', type=int, nargs='+', choices=ANGLES, default=ANGLES)
    p.add_argument('--report-only', action='store_true', help='record results on older implementations')
    args = p.parse_args()
    run(args.output, args.angles, args.step, args.report_only)
