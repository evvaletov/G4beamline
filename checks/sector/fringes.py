#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Isolate fringe-field effects in vacuum with a 2 m wide exit detector."""
import argparse
import csv
from math import pi
from pathlib import Path

import numpy as np

from survey import ANGLES, launch, prepare, values
from reference import R, trajectory

ANGLE = -60
BETA = pi/3
LENGTH = R*BETA


def orbit_points(s):
    """Reference positions at distance s from the entrance of the -60 deg magnet."""
    phi = np.clip(s/R, 0, BETA)
    tangent = s-R*phi
    return np.column_stack((R*(np.cos(phi)-1)-tangent*np.sin(phi),
                            np.zeros_like(s), 1000+R*np.sin(phi)+tangent*np.cos(phi)))


def offset(points, positions):
    """Outward displacement from the design curve at fixed reference stations."""
    x, z = np.asarray(points).T
    u, v = R+x, z-1000
    phi = np.clip(np.arctan2(v, u), 0, BETA)
    cs, sn = np.cos(phi), np.sin(phi)
    along = R*phi+v*cs-u*sn
    outward = u*cs+v*sn-R
    # Step records contain repeated points at volume boundaries and are
    # printed with six significant digits. Remove duplicate stations.
    if np.min(np.diff(along)) < -.01 or along[0] > positions[0] or along[-1]+.01 < positions[-1]:
        raise ValueError('The trajectory does not cover the stations in order')
    indices = np.r_[True, np.diff(along) > 1.e-6]
    return np.interp(positions, along[indices], outward[indices])


def profiles(folder, output, reference, crossing):
    fields = np.loadtxt(folder/'fields.txt')
    stations = np.arange(-199.5, LENGTH+200, 1.)
    if (fields.shape != (len(stations), 10) or not np.isfinite(fields).all()
            or np.max(abs(fields[:, :3]-orbit_points(stations))) > .00051):
        raise ValueError('Unexpected field samples')
    np.savetxt(output/'profile.csv', np.c_[stations, fields[:, 5]], fmt='%.9g',
               delimiter=',', header='s_mm,By_T', comments='')
    positions = np.r_[np.arange(-200, LENGTH+80, 5.), LENGTH+100]
    tracks = np.loadtxt(folder/'trajectory.txt', usecols=(0, 2))
    measured = offset(tracks, positions)
    calculated = offset(reference, positions)
    if not np.isfinite(measured).all() or np.max(abs(measured-calculated)) > .03:
        raise ValueError('Trace and independent trajectory disagree')
    # Check the interpolated global trace, then plot the higher-resolution
    # detector reading and the event of the independent integration.
    if abs(measured[-1]-crossing) > .01:
        raise ValueError('Trace disagrees with the measured crossing')
    measured[-1] = crossing
    np.savetxt(output/'displacement.csv', np.c_[positions, measured, calculated],
               fmt='%.10g', delimiter=',', header='s_mm,track_mm,reference_mm', comments='')


def run(output, version):
    output.mkdir(parents=True, exist_ok=False)
    with (output/'crossings.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(('angle_deg', 'x_mm', 'Px_MeVc', 'ref_x_mm', 'ref_Px_MeVc',
                         'dx_mm', 'dPx_MeVc', 'refinement_mm', 'refinement_MeVc'))
        for angle in ANGLES:
            folder = output / str(angle)
            folder.mkdir()
            deck = prepare(folder, angle, 1, .1)
            deck = deck.replace('ironHeight=140', 'ironHeight=140 ironMaterial=Vacuum')
            deck = deck.replace('width=400 ', 'width=2000 ').replace('coordinates=global',
                                                                      'coordinates=local')
            if angle == ANGLE:
                np.savetxt(folder/'points.txt', orbit_points(np.arange(-199.5, LENGTH+200, 1.)),
                           fmt='%.14g')
                deck += ('trace nTrace=1 oneNTuple=1 format=ascii filename=trajectory.txt '
                         'coordinates=global primaryOnly=1\n')
            else:
                deck = deck.split('probefield')[0]
            (folder/'run.in').write_text(deck)
            log = launch(folder, 'run.in')
            if 'Total geometry errors = 0' not in log:
                raise ValueError(f'Geometry error in {folder}')
            row, = values(folder/'det.txt')
            if abs(row[2]+.5) > .00001 or not np.isfinite(row).all():
                raise ValueError(f'Invalid detector coordinates in {folder}')
            reference = []
            xr, pr = trajectory(angle, 1., version, reference)
            x4, p4 = trajectory(angle, 4., version)
            dx, dp = row[0]-xr, row[3]-pr
            writer.writerow((angle, row[0], row[3], xr, pr, dx, dp, xr-x4, pr-p4))
            print(f'{angle:3} {row[0]:12.6f} {row[3]:12.6f} {dx:+.7f} {dp:+.7f}', flush=True)
            if abs(xr-x4) > 2e-6 or abs(pr-p4) > 2e-6:
                raise ValueError('Check reference integration')
            if not (abs(dx) <= .001 and abs(dp) <= .001):
                raise ValueError('Check the selected implementation and field settings')
            if angle == ANGLE:
                profiles(folder, output, reference, row[0])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('version', choices=('3.08', '2023', 'revised'))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    run(args.output, args.version)
