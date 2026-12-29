# SPDX-License-Identifier: GPL-2.0-or-later
"""Run G4beamline in a separate working directory for each independent model."""
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
BASE = '''physics FTFP_BERT doStochastics=0
param histoFile="" worldMaterial=Vacuum
beam gaussian particle=proton nEvents=1 beamZ=-10
'''


def values(path):
    return [list(map(float, s.split())) for s in path.read_text().splitlines()
            if s.strip() and not s.lstrip().startswith('#')]


def point_file(points):
    return ''.join(' '.join(f'{x:.17g}' for x in p) + '\n' for p in points)


def launch(directory, model, *args, ranks=0, invalid=False):
    exe = os.environ.get('G4BL', 'g4bl')
    command = [exe, model, *args]
    if ranks:
        command = [os.environ.get('MPIEXEC', 'mpiexec'), '-n', str(ranks), *command]
    run = subprocess.run(command, cwd=directory, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True, errors='replace',
                         timeout=int(os.environ.get('G4BL_TIMEOUT', '180')))
    log = run.stdout
    (directory / (model + '.log')).write_text(log)
    if invalid:
        if run.returncode <= 0 or 'Input Errors' not in log or 'printError' not in log:
            raise AssertionError('Expected an input diagnostic.\n' + log[-1600:])
    elif (run.returncode or 'simulation aborted' in log or 'printError' in log
          or 'Fatal Exception' in log or 'Segmentation violation' in log
          or 'simulation complete' not in log):
        raise AssertionError(f'{command} returned {run.returncode}\n{log[-2000:]}')
    return log


class Model(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix='g4bl-')
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)

    def folder(self, name):
        folder = self.work / name
        folder.mkdir()
        return folder

    def check_row(self, actual, expected, atol=2e-6, rtol=2e-7):
        self.assertEqual(len(actual), len(expected))
        for got, want in zip(actual, expected):
            self.assertTrue(math.isclose(got, want, abs_tol=atol, rel_tol=rtol),
                            f'{actual} != {expected}')

    def probe(self, model, points, name='run', **files):
        directory = self.folder(name)
        for filename, data in files.items():
            (directory / filename).write_text(data)
        (directory / 'points.txt').write_text(point_file(points))
        (directory / 'model.in').write_text(BASE + model + '\n' +
            'probefield inputFile=points.txt outputFile=fields.txt\n')
        launch(directory, 'model.in')
        rows = values(directory / 'fields.txt')
        self.assertEqual(len(rows), len(points))
        for row, point in zip(rows, points):
            self.check_row(row[:len(point)], point, atol=0.000501)
        return [row[4:] for row in rows]

    def probe_map(self, data, points, name='run', extra=''):
        return self.probe('fieldmap M filename=m.map\nplace M z=0\n' + extra,
                          points, name, **{'m.map': data})

    def invalid(self, model, name, **files):
        directory = self.folder(name)
        (directory / 'model.in').write_text(BASE + model + '\n')
        for filename, data in files.items():
            (directory / filename).write_text(data)
        return launch(directory, 'model.in', invalid=True)


def run_sector(directory, step=1):
    for name in ('sector.g4bl', 'points.txt', 'protons.txt'):
        shutil.copyfile(HERE / 'sector' / name, directory / name)
    launch(directory, 'sector.g4bl', 'step=' + str(step))
    fields = values(directory / 'fields.txt')
    rows = values(directory / 'orbits.txt')
    # The first proton also crosses the second observation plane later.
    orbits = [r for r in rows if (r[0], round(r[2])) in ((1, 600), (2, 1500))]
    orbits.sort()
    if len(orbits) != 2 or [r[0] for r in orbits] != [1, 2]:
        raise AssertionError(f'Unexpected crossing records {rows}')
    return fields, orbits
