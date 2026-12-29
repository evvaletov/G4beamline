# SPDX-License-Identifier: GPL-2.0-or-later
"""Tests of magnetic and electric components, layouts, precision and parity."""
import shutil

from common import HERE, Model, launch, values

CYL = 'cylinder nR=2 nZ=2 dR=1 dZ=1 Z0=0\n'
GRID = 'grid nX=2 nY=2 nZ=2 dX=1 dY=1 dZ=1\n'
ZERO = [0]*6


def cylinder(rows, header='data'):
    return CYL + header + '\n' + ''.join(
        f'{r},{z}, {rows[r]}\n' for z in (0, 1) for r in (0, 1))


class FieldMaps(Model):
    def test_linear_azimuthal_example(self):
        path = self.folder('azimuthal')
        for name in ['azimuthal.map', 'azimuthal.g4bl']:
            shutil.copyfile(HERE / 'azimuthal' / name, path / name)
        launch(path, 'azimuthal.g4bl')
        launch(path, 'azimuthal.g4bl', 'map=resampled.map', 'out=second.txt', 'save=0')
        rows = values(path / 'first.txt')
        self.assertEqual(len(rows), 5)
        self.assertEqual(rows, values(path / 'second.txt'))
        for x, y, z, t, *fields in rows:
            self.check_row(fields, [-.003*y, .003*x, 0, 0, 0, 0])

    def test_cylinder(self):
        data = cylinder(['0 2 0 0 5', '1 2 3 4 5'], 'extendZ flip=Bphi\ndata')
        points = [(0.5, 0, 0.5), (0, 0.5, 0.5), (0, 0.5, -0.5),
                  (-0.3, -0.4, 0.25), (0, 0, 0.25), (1, 0, 0), (0, 0, 1)]
        rows = self.probe_map(data, points)
        expected = [[.5, 1.5, 2, 2, 0, 5], [-1.5, .5, 2, 0, 2, 5],
                    [1.5, .5, 2, 0, 2, 5], [.9, -1.3, 2, -1.2, -1.6, 5],
                    [0, 0, 2, 0, 0, 5], ZERO, ZERO]
        for row, want in zip(rows, expected):
            self.check_row(row, want)

    def test_legacy(self):
        for i, (tail, er, ez) in enumerate([('', 0, 0), (' 4', 4, 0), (' 4 5', 4, 5)]):
            with self.subTest(columns=i+4):
                data = cylinder(['0 2'+tail, '1 2'+tail])
                row, = self.probe_map(data, [(0.5, 0, 0.5)], str(i))
                self.check_row(row, [.5, 0, 2, er, 0, ez])

    def test_magnetic_only(self):
        data = cylinder(['0 0 0', '0 0 3'], 'data columns=R,Z,Br,Bz,Bphi')
        row, = self.probe_map(data, [(0, .5, .25)], extra=
            'printfield type=cylinder file=out.map nR=3 nZ=2 dR=.25 dZ=.25')
        self.check_row(row, [-1.5, 0, 0, 0, 0, 0])
        text = (self.work / 'run/out.map').read_text()
        self.assertIn('require Bphi\ndata columns=R,Z,Br,Bz,Bphi,Er,Ez', text)
        row, = self.probe_map(text, [(0, .375, .125)], 'readback')
        self.check_row(row, [-1.125, 0, 0, 0, 0, 0])

    def test_blocks_scaling_and_time(self):
        data = '''param normB=2 current=4 normE=2 gradient=1
cylinder nR=2 nZ=2 dR=1 dZ=1 Z0=2
extendZ flip=Bphi,Er
Bphi
0, 2
0, 6
Er
0 4
0 8
Ez
3 3
3 3
time
0 1 1
1 3 2
2 5 3
'''
        rows = self.probe_map(data, [(0, .5, -2.5, 1), (0, .5, 2.5, 0), (0, .5, 1)])
        self.check_row(rows[0], [3, 0, 0, 0, -12, 12])
        self.check_row(rows[1], [-1, 0, 0, 0, 6, 6])
        self.check_row(rows[2], ZERO)

    def test_fine_roundtrip(self):
        data = cylinder(['0 2 0 0 5', '1 2 3 4 5'])
        point = (.015, .02, .0325)
        row, = self.probe_map(data, [point], extra=
            'printfield type=cylinder file=out.map nR=4 nZ=3 dR=.025 dZ=.025 Z0=.02')
        text = (self.work / 'run/out.map').read_text()
        after, = self.probe_map(text, [point], 'readback')
        self.check_row(row, [-.045, .065, 2, .06, .08, 5])
        self.check_row(after, row)

    def test_cartesian_blocks(self):
        # The component i is i*(1 + x + 2*y + 4*z). All corners differ.
        data = GRID + 'extendX flip=By,Ez\nextendZ flip=By,Bz,Ey\n'
        for i, component in enumerate(('Bx', 'By', 'Bz', 'Ex', 'Ey', 'Ez'), 1):
            data += f'{component}\n'
            for j in range(1, 9, 2):
                data += f'{j*i}, {(j+1)*i}\n'
        rows = self.probe_map(data, [(.25, .5, .75), (-.25, .5, -.75), (1, .5, .75)])
        self.check_row(rows[0], [5.25*i for i in (1, 2, 3, 4, 5, 6)])
        self.check_row(rows[1], [5.25*i for i in (1, 2, -3, 4, -5, -6)])
        self.check_row(rows[2], ZERO)

    def test_grid_point_data(self):
        data = '''grid nX=20 nY=2 nZ=2 dX=.1 dY=1 dZ=1
data
1.7 0 0 0 0 0 1 0 0
1.7 0 0 0 0 0 3 0 0
1.8 0 0 0 0 0 7 0 0
'''
        rows = self.probe_map(data, [(1.7, 0, 0), (1.75, 0, 0), (1.7, .5, .25)])
        for row, ex in zip(rows, [3, 5, 1.125]):
            self.check_row(row, [0, 0, 0, ex, 0, 0])

    def test_bad_input(self):
        cases = [GRID+'extendX flip=Byy\n', CYL+'extendZ flip=Bphix\n',
                 CYL+'data column=R,Z,Br,Bz,Bphi\n0 0 0 0 0\n',
                 CYL+'Bphi\n0 1e60\n0 0\n', GRID+'data\n0 0 0 1e60\n',
                 GRID.replace('dX=1', 'X0=-1 dX=1')+'extendX\n',
                 CYL.replace('Z0=0', 'Z0=-1')+'extendZ\n',
                 CYL.replace('Z0=0', 'Z0=1e50'), CYL+'data\n1 0 0 2 3 4 bad\n', CYL+'Bphi\n1 2\n',
                 CYL+'data columns=R,Z,Br,Bz,Bphi,Er,Ez\n1 0 1 2 3 4\n',
                 CYL+'data\n1 0 1 2 3 4 5\n1 1 1 2 3 4\n',
                 GRID+'Ex\n1 2\n3 junk\n5 6\n7 8\n',
                 GRID+'data\n1e30 0 0 1\n', CYL+'data\n0 0 1 nan\n',
                 CYL.replace('dR=1', 'dR=0'), GRID.replace('nX=2', 'nX=1'),
                 GRID+'data\n0 0 0 1 2 3 4 5 6 7\n',
                 CYL+'data\n0 0 0 2 3 4\ntime\n0 1\n0 2\n']
        for i, bad in enumerate(cases):
            with self.subTest(case=i):
                log = self.invalid('fieldmap M filename=m.map\nplace M z=0', str(i),
                                   **{'m.map': bad})
                self.assertIn('BLFieldMap', log)

    def test_map_sections(self):
        point = 'data\n1 0 0 1\n'
        block = 'Bphi\n0 2\n0 2\n'
        cases = [
            CYL+block+point, CYL+point+block, CYL+point+point,
            CYL+'data columns=\n1 0 0 1\n', CYL+'require Ez\n'+point,
            CYL+'Bphi units=tesla\n0 2\n0 2\n', GRID+'Bx text\n'+'0 0\n'*4,
            CYL+'extendZ flip=Bphi,\n'+point, GRID.replace('dX=', 'dx='),
            'param current=2 normX=2\n'+GRID, 'param maxline=80\n'+CYL+'data\n0 0 1'+' '*90,
            CYL+point+'time period=2\n0 1\n1 1\n',
            GRID+'data\n0 0 0 1\x00 2 3\n', GRID+'data\n0 0 0 1 NaN 2 NaN 3 NaN\n',
            CYL+point+'time period=1\n0.1 1\n1.1 1\n',
            CYL+point+'time period=0\n0 1\n1 1\n',
        ]
        for i, data in enumerate(cases):
            with self.subTest(case=i):
                msg = self.invalid('fieldmap M filename=m.map\nplace M z=0', str(i),
                                   **{'m.map': data})
                self.assertIn('BLFieldMap', msg)

    def test_decimal_sizes_and_padding(self):
        # Missing trailing values in a legacy block are zero. Each row
        # starts at the origin even if the preceding row was short.
        data = 'param maxline=2147483647\n' + CYL.replace('nR=2', 'nR=010')+'Bz\n2 1\n'+' '.join(['3']*10)
        rows = self.probe_map(data, [(8.5, 0, 0), (8.5, 0, .5), (.5, 0, 0)])
        self.assertEqual([r[2] for r in rows], [0, 1.5, 1.5])

    def test_periodic_time(self):
        data = CYL+'Bz\n1 1\n1 1\ntime period=2\n-1 3\n0 1\n1 3\n2 1\n3 3\n'
        pts = [(0, 0, 0, t) for t in (-3, -2, -1, 0, 1, 2, 3)]
        for i, text in enumerate((data, data.replace('period=2', '[period=2]'))):
            rows = self.probe_map(text, pts, str(i))
            self.assertEqual([r[2] for r in rows], [3, 1, 3, 1, 3, 1, 3])

    def test_no_overwrite(self):
        existing = self.work/'out.map'
        existing.write_text('retain this file\n')
        (self.work/'test.in').write_text('''param histoFile="" worldMaterial=Vacuum
physics FTFP_BERT doStochastics=0
beam gaussian particle=proton nEvents=1 beamZ=-10
box M height=2 width=2 length=2 material=Vacuum
place M z=10
printfield type=cylinder file=out.map nR=2 nZ=2 dR=1 dZ=1
''')
        with self.assertRaises(AssertionError):
            launch(self.work, 'test.in')
        self.assertIn('Output failed', (self.work/'test.in.log').read_text())
        self.assertEqual(existing.read_text(), 'retain this file\n')

    def test_offset_upper_face(self):
        # The quotient at z=1000.3 rounds down to 2.999999999999545.
        import math
        maps = ['cylinder nR=2 nZ=4 dR=3 Z0=1000 dZ=.1\nBz\n'+'1 1\n'*4,
                'grid nX=2 nY=2 nZ=4 dX=3 dY=3 Z0=1000 dZ=.1\nBz\n'+'1 1\n'*8]
        hi = 1000.3
        points = [(.1, .1, z) for z in (math.nextafter(hi, 0), hi, math.nextafter(hi, math.inf))]
        for i, data in enumerate(maps):
            # Include the whole grid inside the world.
            rows = self.probe_map(data, points, str(i), extra=
                'box marker height=1 width=1 length=1 material=Vacuum\n'
                'place marker x=20 y=20 z=2000')
            self.assertEqual([r[2] for r in rows], [1, 0, 0])

    def test_reflection_is_about_zero(self):
        data = '''grid nX=2 nY=2 nZ=2 dX=1 dY=1 dZ=1 X0=2 Y0=2 Z0=2
extendX flip=Bx
extendY flip=Bx
extendZ flip=By
Bx
1 1
1 1
1 1
1 1
By
2 2
2 2
2 2
2 2
'''
        points = [(2.5, 2.5, 2.5), (-2.5, 2.5, 2.5), (-2.5, -2.5, -2.5),
                  (1.5, 2.5, 2.5), (2.5, -3, 2.5)]
        rows = self.probe_map(data, points)
        self.assertEqual([r[:2] for r in rows], [[1, 2], [-1, 2], [1, -2], [0, 0], [0, 0]])

    def test_radial_only(self):
        data = cylinder(['0', '2'])
        row, = self.probe_map(data, [(0, .5, .25)])
        self.check_row(row, [0, 1, 0, 0, 0, 0])

    def test_expression(self):
        model = ('fieldexpr M length=20 radius=5 nR=3 nZ=3 Bphi=0.2*r Ez=1 '
                 'time=1+t tmin=0 tmax=2 nT=3\nplace M z=0\n')
        points = [(0, 2, 0, t) for t in (-1, .5, 1, 5)]
        rows = self.probe(model, points)
        for row, factor in zip(rows, (1, 1.5, 2, 3)):
            self.check_row(row, [-.4*factor, 0, 0, 0, 0, factor])

    def test_invalid_expression_maps(self):
        for i, args in enumerate(('radius=1 nR=1', 'width=0 height=10', 'radius=10 nZ=1',
                                  'radius=10 time=t nT=1 tmax=1', 'radius=10 time=t',
                                  'radius=10 Bphi=1e60', 'width=10 height=10 Ex=1e60')):
            with self.subTest(options=args):
                log = self.invalid(f'fieldexpr M length=20 {args}\nplace M z=0', str(i))
                self.assertIn('fieldexpr:', log)
                self.assertNotIn('Segmentation violation', log)
