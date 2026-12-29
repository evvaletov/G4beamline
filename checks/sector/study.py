#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Measure and check the sector example with one installation of G4beamline."""
import argparse
import csv
import math
from pathlib import Path
from shutil import copyfile
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import launch, values

P = 299.792458  # MeV/c
R = 1000.0     # mm, the bending radius for a singly charged particle in 1 T
STEPS = (5, 2, 1, .5, .25, .1)
XS = range(-195, 2200, 10)
ZS = range(-95, 2100, 10)
YS = (0, 41)


def nominal(x, y, z):
    """Independent polar-coordinate aperture test, global coordinates in mm."""
    rho = math.hypot(1000-x, z-1000)
    phi = math.atan2(z-1000, 1000-x)
    # The exit belongs to a following magnet. Allow for rounding when
    # constructing a point on a circle and transforming it back to polar form.
    eps = 8*math.ulp(1.0)
    return (abs(y) <= 40 and 900-eps*R <= rho <= 1100+eps*R
            and 0 <= phi < math.pi/3-eps)


def region(x, y, z):
    """Distinct contributions predicted for this window, including legacy ones."""
    if nominal(x, 0, z):
        return 'body' if abs(y) <= 40 else 'above'
    if nominal(2000-x, 0, 2000-z):
        return 'opposite'
    if 1900 <= x <= 2100 and z > 1000:
        return 'strip'
    return 'outside'


def reference(event, z, legacy):
    """Position and momentum on a constant-z plane, including the drift."""
    x0, z0 = {1: (1900, 500), 2: (100, 1400)}[event]
    distance = z-z0
    if event == 1 and not legacy:
        return x0, 0, P
    # In the opposite sector, the first intersection with rho = 900 mm
    # occurs at s + 0.2 sqrt(R^2-s^2) = 450 mm. Use the smaller root.
    exit_z = (900-math.sqrt(134000))/2.08
    s = min(distance, exit_z) if event == 1 else distance
    a = math.sqrt(R**2-s**2)
    return x0-R+a-(distance-s)*s/a, -P*s/R, P*a/R


def scan(folder, output, legacy, early):
    counts = {}
    records = iter(values(folder/'fields.txt'))
    with (output/'field.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(('x_mm', 'y_mm', 'z_mm', 'By_T', 'region'))
        for y in YS:
            for z in ZS:
                for x in XS:
                    row = next(records)
                    label = region(x, y, z)
                    by = int(label != 'outside' if legacy else nominal(x, 0 if early else y, z))
                    if row != [x, y, z, 0, 0, by, 0, 0, 0, 0]:
                        raise ValueError(f'Expected By = {by} T in {label}, got {row}')
                    if row[5]:
                        key = (y, label)
                        counts[key] = counts.get(key, 0) + 1
                    writer.writerow((x, y, z, row[5], label))
    if next(records, None) is not None:
        raise ValueError('Extra field records')
    print('Nonzero field points on each plane', flush=True)
    for y in YS:
        print(y, {k: n for (plane, k), n in counts.items() if plane == y})


def sample(output, legacy):
    """Sample orbit 1 on ten planes in a separate run for the illustration."""
    folder = output/'sample'
    folder.mkdir()
    for name in ('points.txt', 'protons.txt'):
        copyfile(HERE/name, folder/name)
    text = (HERE/'sector.g4bl').read_text()
    text = text.replace('z=600,1500 file=', 'zloop=600:1500:100 require=EventID==1 file=')
    (folder/'sector.g4bl').write_text(text)
    launch(folder, 'sector.g4bl', 'step=.25')
    rows = values(folder/'orbits.txt')
    if [(r[0], r[2]) for r in rows] != [(1, z) for z in range(600, 1501, 100)]:
        raise ValueError(f'Unexpected orbit sample {rows}')
    with (output/'sample.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(('z_mm', 'x_mm', 'Px_MeVc', 'Pz_MeVc', 'By_T'))
        for event, x, z, px, pz, by in rows:
            exact = reference(event, z, legacy)
            if abs(exact[0]-x) > .25 or abs(exact[1]-px) > .1:
                raise ValueError(f'Unexpected sample at z={z}')
            writer.writerow((z, x, px, pz, by))


def run(output, legacy, early):
    output.mkdir(parents=True, exist_ok=False)
    sample(output, legacy)
    with (output/'tracking.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(('step_mm', 'EventID', 'z_mm', 'x_mm', 'Px_MeVc', 'Pz_MeVc',
                         'By_T', 'x_exact_mm', 'Px_exact_MeVc', 'Pz_exact_MeVc',
                         'dx_mm', 'dPx_MeVc', 'dPz_MeVc'))
        for step in STEPS:
            folder = output/f'step-{step}'
            folder.mkdir()
            for name in ('sector.g4bl', 'protons.txt', 'points.txt'):
                copyfile(HERE/name, folder/name)
            if step == 1:
                with (folder/'points.txt').open('w') as points:
                    for y in YS:
                        for z in ZS:
                            for x in XS:
                                print(x, y, z, file=points)
            launch(folder, 'sector.g4bl', f'step={step}')
            if step == 1:
                scan(folder, output, legacy, early)
            crossings = sorted(values(folder/'orbits.txt'), key=lambda row: (row[0], row[2]))
            if [(r[0], r[2]) for r in crossings] != [(1, 600), (1, 1500), (2, 1500)]:
                raise ValueError(f'Unexpected crossings {crossings}')
            for event, x, z, px, pz, by in crossings:
                exact = reference(event, z, legacy)
                residual = [a-b for a, b in zip((x, px, pz), exact)]
                writer.writerow([step, int(event), z, x, px, pz, by, *exact, *residual])
                print(f'{step:5g} {event:.0f} {z:4.0f} {x:14.8f} {px:13.8f}'
                      f' {residual[0]:+.3g} {residual[1]:+.3g}')
                if by != int(event == 2 or (legacy and z == 600)):
                    raise ValueError(f'Unexpected field at event {event}, z = {z}')
                # The long 3.08 orbit crosses a discontinuity unmarked by a
                # volume boundary. Its integration error depends on step size.
                tolerance = step if legacy and event == 1 and z == 1500 else .001
                if any(abs(v) > tolerance for v in residual):
                    raise ValueError(f'Unexpected orbit residuals {residual}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='new directory for CSV files and individual runs')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--original', action='store_true',
                        help='expect the original 3.08 sector implementation')
    group.add_argument('--early', action='store_true',
                       help='expect the April 2023 sector modification')
    args = parser.parse_args()
    run(args.output, args.original, args.early)
