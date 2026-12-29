#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Check step-size dependence in the 3.08 test105 hard-edge magnet.

Run once per executable. Keep the 3.08 input, changing only maxStep and,
in the second series, the five integration controls. The reference is the
intersection of a circle and the exit plane, followed by a straight drift.
"""
import argparse
import csv
from pathlib import Path

from controls import ACCURACY, blocks, simulate, source
from orbits import single_bend
from common import values


def convergence(output):
    output.mkdir(parents=True)
    name = 'test105'
    original = blocks(source(name))
    # Four records include a reference, a centreline and a global reading
    # at 1500 mm, followed by the physical detector 0.1 mm downstream.
    _, centreline, _, _ = single_bend()
    x0, px0 = centreline[0], centreline[3]
    failures = []
    with (output/'convergence.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(('tolerances', 'maxStep_mm', 'x_mm', 'Px_MeVc', 'dx_mm', 'dPx_MeVc'))
        for series, settings in (('default', ''), ('tight', ACCURACY)):
            for step in (100, 10, 1, .25, .1, .01):
                directory = simulate(output/f'{series}-{step}', name, original, step, settings)
                _, centre, _, _ = values(directory/(name+'.txt'))
                x, px = centre[0], centre[3]
                dx, dp = x-x0, px-px0
                writer.writerow((series, step, x, px, dx, dp))
                print(f'{series:7s} {step:6g} {x:10.5f} {px:10.5f} {dx:+.7f} {dp:+.7f}', flush=True)
                if (settings or step == .01) and not (abs(dx) < .002 and abs(dp) < .0006):
                    failures.append((series, step, dx, dp))
    if failures:
        raise ValueError(f'Check the integrations at {failures}')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output', type=Path, help='new output directory')
    convergence(p.parse_args().output)
