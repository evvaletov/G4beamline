#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Reproduce the hard-edge regression controls with a separate 3.08 executable.

Run in a Git checkout with G4BL pointing to the build-only revision below.
No reference files are written. Exact text comparisons use the recorded
Geant4 version and ASCII formatting. The simulator tests themselves use
the original g4bltest numerical tolerances.
"""
import argparse
import os
from pathlib import Path
import subprocess
import sys

from orbits import single_bend

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
from common import launch

BASE = '358b17b0dd75aaf8a7b3ea09eea095a3b421781e'
ACCURACY = 'minStep=1e-5 deltaOneStep=1e-6 deltaIntersection=1e-6 epsMin=1e-9 epsMax=1e-7'


def equal(a, b, label):
    if a != b:
        raise ValueError('Control does not agree with '+label)


def blocks(text):
    result = {}
    key = None
    for line in text.splitlines():
        if line.startswith('=file '):
            key = line.split()[1]
            result[key] = []
        elif line.startswith('='):
            key = None
        elif key:
            result[key].append(line.rstrip())
    return result


def source(name):
    return subprocess.check_output(['git', 'show', BASE+':test/'+name], cwd=ROOT, text=True)


def simulate(folder, name, original, step=.25, accuracy=ACCURACY):
    folder.mkdir()
    deck = original[name+'.in']
    if sum('maxStep=10' in s for s in deck) != 1:
        raise ValueError('Unexpected 3.08 settings')
    prefix = 'param '+accuracy+'\n' if accuracy else ''
    (folder/(name+'.in')).write_text(prefix+'\n'.join(deck).replace('maxStep=10', f'maxStep={step}')+'\n')
    (folder/(name+'.beam')).write_text('\n'.join(original[name+'.beam'])+'\n')
    launch(folder, name+'.in')
    return folder


def check(output):
    if not os.getenv('G4BL'):
        raise ValueError('Set G4BL to the full path to g4bl built at '+BASE)
    output.mkdir(parents=True)
    for name, step in [('test047', '1'), ('test048', '0.25'), ('test105', '1'), ('test106', '1')]:
        path = 'test/'+name
        base = source(name)
        new = (ROOT/path).read_text()
        # Includes the comparison tolerances, file list and tuning checks.
        equal([s for s in base.splitlines() if s.startswith('=')],
              [s for s in new.splitlines() if s.startswith('=')], name+' directives')
        original, current = blocks(base), blocks(new)
        expected = original.copy()
        old_deck = [s.replace(' maxStep=10', '') for s in original[name+'.in']]
        line = 'param maxStep='+step+' '+ACCURACY
        deck = [s for s in current[name+'.in'] if s and not s.startswith('#')]
        equal(deck.count(line), 1, name+' step control')
        deck.remove(line)
        equal(deck, [s for s in old_deck if s and not s.startswith('#')], name+' input')
        del expected[name+'.in'], current[name+'.in']
        if name == 'test105':
            key = name+'.good'
            comments = [s for s in original[key] if s.startswith('#')]
            expected[key] = comments + [' '.join(f'{x:.9g}' for x in row)+' -13 1 1 0 1'
                                       for row in single_bend()]
        elif name in ('test048', 'test106'):
            run = simulate(output/name, name, original)
            for suffix in (['.printf', '.AF', '.zntuple'] if name == 'test048' else ['']):
                key = name+suffix+'.good'
                measured = [s.rstrip() for s in (run/(name+suffix+'.txt')).read_text().splitlines()]
                if name == 'test106':
                    start = original[key].index('#survey using reference coordinates')
                    equal(measured[start], original[key][start], 'survey block')
                    measured[:start] = original[key][:start]
                equal(sum(bool(s) and not s.startswith('#') for s in measured),
                      sum(bool(s) and not s.startswith('#') for s in original[key]), key+' length')
                expected[key] = measured
        for key, rows in expected.items():
            equal(rows, current[key], key)
        print(name, 'OK', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='new working directory for test048 and test106')
    check(parser.parse_args().output)
