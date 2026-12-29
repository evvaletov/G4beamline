# SPDX-License-Identifier: GPL-2.0-or-later
"""Analytic checks for sector geometry, vector rotation, fringes and tracking."""
from decimal import Decimal, localcontext
import math

from common import HERE, Model, launch, point_file, run_sector, values
from sector.harmonics import vacuum_field
from sector.orbits import single_bend, six_bends

BEND = """{kind}sectorbend M angle={angle} fieldCenterRadius=1000 fieldInnerRadius=900 fieldOuterRadius=1100 fieldHeight=80 ironInnerRadius=850 ironOuterRadius=1150 ironHeight=140 {strength}
"""
WORLD = """box marker height=1 width=1 length=1 material=Vacuum
place marker x=2500 y=500 z=2500
"""


def bend(angle, strength='DipoleField=1', kind='generic'):
    return BEND.format(kind=kind, angle=angle, strength=strength)


def arc(sign, angle, r=1000, y=0, ds=0):
    """Position at a given azimuth, displaced by ds along the tangent."""
    a = math.radians(angle)
    return (sign*(1000 - r*math.cos(a) + ds*math.sin(a)), y,
            r*math.sin(a) + ds*math.cos(a))


def enge(u):
    coefficients = (.478959, 1.911289, -1.185953, 1.630554, -1.082657, .318111)
    poly = sum(c*u**k for k, c in enumerate(coefficients))
    return 1/(1+math.exp(poly))


def profile_derivatives(distance, depth):
    """Finite differences in outward distance in mm for the dipole envelope."""
    def f(d):
        coeff = '.478959 1.911289 -1.185953 1.630554 -1.082657 .318111'
        p = sum(Decimal(c)*(d / depth)**k for k, c in enumerate(coeff.split()))
        return 1/(1+p.exp())
    with localcontext() as ctx:
        ctx.prec = 48
        h = Decimal('0.00001')
        a, b, c, d, e = [f(Decimal(distance)+j*h) for j in range(-2, 3)]
        return tuple(map(float, [c, (d-b)/(2*h), (d-2*c+b)/h**2,
                                 (e-2*d+2*b-a)/(2*h**3)]))


class Sectors(Model):
    def test_hard_edge(self):
        # The example uses global coordinates with the entrance at z=1 m.
        # Its mesh misses the plane itself. Include exact faces separately.
        from sector.study import nominal
        for r in (900, 1000, 1100):
            self.assertTrue(nominal(1000-r, 40, 1000))
            self.assertFalse(nominal(1000-r/2, 0, 1000+r*math.sqrt(.75)))
        edge = 1000+1000*math.sqrt(.75)
        self.assertTrue(nominal(500, 0, edge-1e-7))
        self.assertFalse(nominal(500, 0, edge+1e-7))
        for angle in [30, -30, 60, -60, 90, -90]:
            with self.subTest(angle=angle):
                a, s = abs(angle), 1 if angle > 0 else -1
                good = [arc(s, q) for q in (0, .2*a, .5*a, .9*a, a-.001)]
                good += [arc(s, .3*a, r=r) for r in (900, 1100)]
                bad = [(s*2000-x, y, -z) for x, y, z in good]
                bad += [arc(s, .4*a, r=r) for r in (899.9, 1100.1)]
                bad += [arc(s, .4*a, y=y) for y in (40.01, -40.01)]
                bad += [arc(s, a), arc(s, a, ds=.01), arc(s, 0, ds=-.01)]
                model = bend(angle) + 'place M z=0\nsurvey file=survey.txt\n' + WORLD
                rows = self.probe(model, good+bad, str(angle))
                for i, row in enumerate(rows):
                    self.check_row(row, [0, int(i < len(good)), 0, 0, 0, 0])
                survey = (self.work / str(angle) / 'survey.txt').read_text()
                line, = [v for v in survey.splitlines() if v.startswith('genericsectorbend ')]
                self.check_row(list(map(float, line.split()[-3:])), arc(s, a), atol=.00051)

    def test_rotated_parent(self):
        for kind, strength in [('generic', 'DipoleField=1'), ('ideal', 'By=1')]:
            model = ('box P height=4600 width=4600 length=4600 material=Vacuum\n' +
                     bend(-60, strength, kind) +
                     'place M parent=P z=0\nplace P rotation=Z90 x=20 z=100\n')
            x, y, z = arc(-1, 25)
            good, ghost = self.probe(model, [(20, x, z+100), (20, -2000-x, 100-z)], kind)
            self.check_row(good, [-1, 0, 0, 0, 0, 0])
            self.check_row(ghost, [0]*6)

    def test_iron_interface(self):
        # Shoot a neutral test particle normally through the common
        # cylindrical (or horizontal) boundary. Its first step should
        # end at the iron, and the next at the outside of the yoke.
        for sign in (1, -1):
            for vertical in (False, True):
                folder = self.folder(f'wall-{sign}-{vertical}')
                x, _, z = arc(sign, 15, r=500 if vertical else 599)
                rotation = 'X-90' if vertical else f'Y{-sign*75}'
                (folder/'wall.in').write_text(f'''param histoFile="" worldMaterial=Vacuum maxStep=500
physics FTFP_BERT doStochastics=0
beam gaussian particle=geantino nEvents=1 meanMomentum=200 beamX={x} beamY={39 if vertical else 0} beamZ={z} rotation={rotation}
idealsectorbend M angle={30*sign} fieldCenterRadius=1000 fieldInnerRadius=400 fieldOuterRadius=600 fieldHeight=80 ironInnerRadius={300 if vertical else 600} ironOuterRadius=900 ironHeight=200 By=1.5
place M z=0
trace nTrace=1 oneNTuple=1 format=asciiExtended filename=track.txt coordinates=global primaryOnly=1
''')
                log = launch(folder, 'wall.in')
                self.assertNotIn('GeomSolids1001', log)
                self.assertNotIn('GeomVol1002', log)
                self.assertIn('0 Stuck Tracks', log)
                path = [row[19] for row in values(folder/'track.txt')]
                self.check_row(path[:3], [0, 1, 61 if vertical else 301])
                self.assertTrue(all(b > a for a, b in zip(path, path[1:])))

    def test_rotated_iron(self):
        # With the bend rotated about y the field is parallel to both
        # trajectories. Only the proton through the sector hits the iron.
        for kind, strength in [('generic', 'DipoleField=1 fringe=0'), ('ideal', 'By=1')]:
            for sign in (1, -1):
                with self.subTest(kind=kind, sign=sign):
                    folder = self.folder(f'{kind}{sign}')
                    x, _, z = arc(sign, 15)
                    # An on-orbit point and its image through the centre.
                    pair = [(z, 100-x), (-z, 100-2*sign*1000+x)]
                    (folder/'particles.txt').write_text('#BLTrackFile\n#columns\n' + ''.join(
                        f'{X} -100 {Z} 0 200 0 0 2212 {i} 1 0 1\n'
                        for i, (X, Z) in enumerate(pair, 1)))
                    model = """param histoFile="" worldMaterial=Vacuum maxStep=1
physics FTFP_BERT doStochastics=0
beam ascii filename=particles.txt
""" + bend(sign*30, strength+' kill=1', kind) + """place M z=100 rotation=Y90
virtualdetector D width=5000 height=5000 length=1 filename=det.txt format=ascii
place D rotation=X-90 y=150 z=0
probefield inputFile=points.txt outputFile=fields.txt
"""
                    (folder/'model.in').write_text(model)
                    (folder/'points.txt').write_text(point_file([(X, 0, Z) for X, Z in pair]))
                    log = launch(folder, 'model.in')
                    self.assertIn('Total geometry errors = 0', log)
                    field, ghost = values(folder/'fields.txt')
                    self.check_row(field[4:], [0, 1, 0, 0, 0, 0])
                    self.check_row(ghost[4:], [0]*6)
                    self.assertEqual([v[8] for v in values(folder/'det.txt')], [2])

    def test_fringe(self):
        for angle in [60, -60, 90, -90]:
            with self.subTest(angle=angle):
                a, s = abs(angle), 1 if angle > 0 else -1
                model = bend(angle, 'DipoleField=1 fringe=1')+'place M z=0\n'+WORLD
                points, expected = [], []
                for d in (0, 20, 40, 80):
                    points.extend([arc(s, 0, ds=-d), arc(s, a, ds=d)])
                    expected.extend([enge(d/80)]*2)
                points.extend([arc(s, a/4), arc(s, 3*a/4), arc(s, a, ds=800),
                               arc(s, 0, ds=-800), arc(s, a, y=41, ds=20),
                               arc(s, a, r=1150, ds=20), (s*2000, 0, -20)])
                expected.extend([1, 1, 0, 0, 0, 0, 0])
                # At the entrance, dBs/dy equals dBy/ds at the reference orbit.
                points += [arc(s, 0, y=.1), arc(s, 0, y=-.1)]
                rows = self.probe(model, points, str(angle))
                for row, by in zip(rows, expected):
                    self.check_row(row, [0, by, 0, 0, 0, 0])
                derivative = (enge(-.0001)-enge(.0001))/.0002/80
                self.assertAlmostEqual((rows[-2][2]-rows[-1][2])/.2, derivative, delta=6e-6)

    def test_dipole_fringe_vectors(self):
        # With xi measured inwards, the cubic solution follows from
        # V = f*y - (1+2*xi/R)*f''*y^3/6 through degree four in (xi,y).
        # The tangent derivative has scale factor 1/(1-xi/R).
        for angle in (37, -37, 90, -90):
            sign = 1 if angle > 0 else -1
            points, expected = [], []
            for end in (-1, 1):
                for d in (-60, -10, 10, 60):
                    f, fp, fpp, fppp = profile_derivatives(d, 100)
                    a = 0 if end < 0 else math.radians(abs(angle))
                    # Inside the arc, the distance is measured along the
                    # reference circle. Outside, continue on the tangent.
                    a += end*min(d, 0)/1000
                    inv_r = .001 if d < 0 else 0
                    for xi in (-50, 0, 50):
                        u = xi*inv_r
                        for y in (-39, -12, 12, 39):
                            bx = -inv_r*fpp*y**3/3
                            by = f-(1+2*u)*fpp*y**2/2
                            bs = end*(fp*y*(1+u+u*u)-fppp*y**3/6)
                            c, t = math.cos(a), math.sin(a)
                            points.append(arc(sign, math.degrees(a), 1000-xi,
                                              y, end*max(d, 0)))
                            expected.append([sign*(bx*c+bs*t), by, bs*c-bx*t, 0, 0, 0])
            model = bend(angle, 'DipoleField=1 fringe=1 fringeFactor=1.25')
            rows = self.probe(model+'place M z=0\n'+WORLD, points, str(angle))
            for point, row, want in zip(points, rows, expected):
                with self.subTest(angle=angle, point=point):
                    self.check_row(row, want, atol=5.1e-7, rtol=0)

    def test_combined_function(self):
        # Construct the scalar potential for independently specified
        # normal and skew median-plane data in each smooth region.
        normal = (.83, -2.4, 16, -141)
        skew = (0, .71, -10.1, 76.5)
        strength = ('DipoleField=.83 QuadrupoleField=-2.4 SextupoleField=16 '
                    'OctupoleField=-141 SkewQuadrupoleField=.71 '
                    'SkewSextupoleField=-10.1 SkewOctupoleField=76.5')
        for angle in (47, -47, 90, -90):
            sign = 1 if angle > 0 else -1
            for fringe in (0, 1):
                suffix = ' fringe=1 fringeFactor=1.25' if fringe else ' SolenoidalField=.47'
                model = bend(angle, strength+suffix)+'place M z=0\n'+WORLD
                points, expected = [], []
                for end in (-1, 1):
                    for d in ((-90, -3, 3, 90) if fringe else (-90,)):
                        a = 0 if end < 0 else math.radians(abs(angle))
                        a += end*min(d, 0)/1000
                        for x in (-45, 0, 45):
                            for y in (-36, -15, 0, 21, 36):
                                bx, by, bs = vacuum_field(
                                    x, y, -.001 if d < 0 else 0, normal, skew,
                                    d, 100*fringe, end, 0 if fringe else .47)
                                c, s = math.cos(a), math.sin(a)
                                points.append(arc(sign, math.degrees(a), 1000-x, y,
                                                  end*max(d, 0)))
                                expected.append([sign*(bx*c+bs*s), by, bs*c-bx*s, 0, 0, 0])
                rows = self.probe(model, points, f'{angle}-{fringe}')
                for point, row, want in zip(points, rows, expected):
                    with self.subTest(angle=angle, fringe=fringe, point=point):
                        self.check_row(row, want, atol=5.1e-7, rtol=0)

    def test_ideal_analytic_orbits(self):
        # Reuse the two release inputs, ignoring every stored output.
        for number in ('047', '105'):
            stem = 'test'+number
            directory = self.folder(stem)
            text = (HERE.parent/'test'/stem).read_text()
            for ext in ['.in', '.beam']:
                section = text.split('=file '+stem+ext, 1)[1].split('\n', 1)[1]
                (directory/(stem+ext)).write_text(section.split('\n=', 1)[0]+'\n')
            log = launch(directory, stem+'.in')
            self.assertNotIn('GeomVol1002', log)
            self.assertIn('Total geometry errors = 0 ', log)
            rows = values(directory/(stem+'.txt'))
            if number == '047':
                beam = values(directory/(stem+'.beam'))
                expected = [six_bends(row[3], row[4]) for row in beam]
                self.assertEqual(len(rows), 9)
                self.assertIn("tune 'Bfield' complete", log)
            else:
                expected = list(single_bend())
            self.assertEqual(len(rows), len(expected))
            for row, want in zip(rows, expected):
                self.check_row(row[:3], want[:3], atol=.006, rtol=0)
                self.check_row(row[3:6], want[3:6], atol=.0006, rtol=0)
                self.check_row(row[6:7], want[6:7], atol=.00006, rtol=0)

    def test_tangent(self):
        for s in [1, -1]:
            angles = [10, 30, 50]
            model = bend(60*s, 'SolenoidalField=1')+'place M z=0\n'+WORLD
            rows = self.probe(model, [arc(s, q) for q in angles], str(s))
            for alpha, row in zip(angles, rows):
                a = math.radians(alpha)
                self.check_row(row, [s*math.sin(a), 0, math.cos(a), 0, 0, 0])

    def test_curvature(self):
        # For a current-free toroidal field rho*Bs is constant. The sector
        # series retains (1-x/R)^(-1) through cubic order. An outward instead
        # of inward x convention changes the sign of both odd powers.
        for sign in (-1, 1):
            for kind in ('SolenoidalField=1', 'QuadrupoleField=4'):
                points, expected = [], []
                for x in (-50, 50):
                    for angle in (15, 45):
                        a, y = math.radians(angle), 20
                        u = x/1000
                        if kind.startswith('S'):
                            bx, by, bs = 0, 0, 1+u+u**2+u**3
                        else:
                            # Local gradient 4 T/m. div B = 0 fixes the
                            # curvature correction to By, +G*y^2/(2R).
                            bx = .004*(y+y**3/6e6)
                            by = .004*(x+y*y*(1+u)/2000)
                            bs = 0
                        points.append(arc(sign, angle, 1000-x, y))
                        expected.append([sign*(bs*math.sin(a)+bx*math.cos(a)), by,
                                         bs*math.cos(a)-bx*math.sin(a), 0, 0, 0])
                rows = self.probe(bend(sign*60, kind)+'place M z=0\n'+WORLD,
                                  points, f'{sign}-{kind[:3]}')
                for row, target in zip(rows, expected):
                    self.check_row(row, target, atol=6e-7, rtol=0)

    def test_pole_face_rotation(self):
        # The old transform discarded rotations smaller than 1.e-8 rad.
        # At R=1 m its translation error reached 10 nm. Check each side
        # of each face 4 nm away, then repeat with the rotation reversed.
        for sign in (1, -1):
            tilt = sign*5.e-7
            c, s = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
            points = []
            for angle in (0, 60):
                for offset in (-4.e-6, 0, 4.e-6):
                    x, y, z = arc(sign, angle, ds=offset)
                    points.append((x*c+z*s, y, z*c-x*s))
            model = bend(sign*60) + f'place M z=0 rotation=Y{tilt:.10f}\n' + WORLD
            rows = self.probe(model, points, f'tilt{sign}')
            self.assertEqual([r[1] for r in rows], [0, 1, 1, 1, 0, 0])

    def test_rotated_entrance(self):
        # In a parent rotated about y by 90 degrees, positive local x
        # is along global -z. The log and survey must refer to the
        # entrance, independently of the sign of the curvature.
        for kind, strength in [('generic', 'DipoleField=1'), ('ideal', 'By=1')]:
            model = ('box P height=4000 width=4000 length=4000 material=Vacuum\n' +
                     bend(-60, strength, kind) +
                     'place M parent=P z=250 x=150\nplace P rotation=Y90 z=1200\n'
                     'survey file=survey.txt\n')
            self.probe(model, [(250, 0, 1050)], kind)
            log = (self.work/kind/'model.in.log').read_text()
            self.assertIn('relZ=250.0 globZ=1050.0', log)
            survey = (self.work/kind/'survey.txt').read_text()
            row, = [line for line in survey.splitlines() if line.startswith(kind+'sectorbend ')]
            self.check_row(list(map(float, row.split()[2:5])), [250, 0, 1050], atol=.00051)

    def test_geometry_resolution(self):
        for i, settings in enumerate(('angle=1e-8', 'fieldHeight=1e-11',
                                      'ironOuterRadius=850.00000000001')):
            log = self.invalid(bend(60)+'place M z=0 '+settings, str(i))
            self.assertIn('below Geant4 geometry resolution', log)
        # Round-off at the outer edge must not leave a hollow iron shell
        # with a wall thinner than Geant4's radial tolerance.
        model = bend(60).replace('ironOuterRadius=1150', 'ironOuterRadius=1100.00000000001')
        model = model.replace('ironInnerRadius=850', 'ironInnerRadius=900').replace(
            'ironHeight=140', 'ironHeight=80')
        row, = self.probe(model+'place M z=0\n'+WORLD, [arc(1, 30)], 'thin')
        self.check_row(row, [0, 1, 0, 0, 0, 0])
        log = (self.work/'thin'/'model.in.log').read_text()
        self.assertNotIn('GeomSolids1001', log)
        self.assertNotIn('GeomVol1002', log)

    def test_geometry_participation(self):
        # A small sibling inside a bend must be detected even when none of
        # the sampled points on the sector lies on the sibling.
        for name, kind, sign, y, extra, intersects in [
                ('field', 'generic', 1, 0, '', True),
                ('iron', 'generic', -1, 55, '', True),
                ('clear', 'generic', -1, 80, '', False),
                ('filled', 'ideal', -1, 0, '', True),
                ('open', 'ideal', 1, 0, 'openAperture=1', False),
                ('shell', 'ideal', 1, 55, 'openAperture=1', True)]:
            with self.subTest(name=name):
                x, _, z = arc(sign, 30)
                strength = 'By=1' if kind == 'ideal' else 'DipoleField=1'
                model = (bend(60*sign, strength+' '+extra, kind)+'place M z=0\n'+WORLD+
                         'box test height=2 width=2 length=2 material=Vacuum\n'
                         f'place test x={x} y={y} z={z}\n')
                row, = self.probe(model, [arc(sign, 20)], name)
                self.check_row(row, [0, 1, 0, 0, 0, 0])
                log = (self.work/name/'model.in.log').read_text()
                self.assertNotIn('does not participate', log)
                self.assertEqual('Total geometry errors = 0 ' in log, not intersects)
                if intersects:
                    self.assertIn(f"box 'test' intersects {kind}sectorbend 'M'", log)

    def test_geometry_survey_points(self):
        # Now only points on the outer radius of the placed sector can
        # reveal that it leaves its enclosing volume.
        model = ('box P height=4000 width=4000 length=2000 material=Vacuum\n'
                 + bend(-90)+'place M parent=P z=0\nplace P z=0\n'+WORLD)
        self.probe(model, [arc(-1, 30)], 'parent')
        log = (self.work/'parent/model.in.log').read_text()
        self.assertIn("genericsectorbend 'M' extends outside box 'P'", log)

    def test_no_iron(self):
        for kind, strength in [('generic', 'DipoleField=1'), ('ideal', 'By=1')]:
            for i, shell in enumerate(['', 'ironInnerRadius=900 ironOuterRadius=1100 ironHeight=80']):
                text = bend(60, strength, kind).replace(
                    'ironInnerRadius=850 ironOuterRadius=1150 ironHeight=140', shell)
                name = f'{kind}-{i}'
                row, = self.probe(text+'place M z=0\n'+WORLD, [arc(1, 30)], name)
                self.check_row(row, [0, 1, 0, 0, 0, 0])
                log = (self.work/name/'model.in.log').read_text()
                self.assertNotIn('GeomSolids1001', log)
                self.assertNotIn('GeomVol1002', log)

    def test_placement_parameters(self):
        for kind, strength in [('generic', 'DipoleField=1'), ('ideal', 'By=1')]:
            bad = ['angle=120', 'angle=0', 'fieldHeight=0',
                   'ironInnerRadius=1300 ironOuterRadius=1200',
                   'ironHeight=80 ironInnerRadius=1100 ironOuterRadius=900']
            if kind == 'generic':
                bad.append('fringe=1 fringeFactor=0')
            model = bend(60, strength, kind)
            for i, args in enumerate(bad):
                with self.subTest(kind=kind, args=args):
                    log = self.invalid(model+'place M z=0 '+args, kind+str(i))
                    self.assertIn(kind+'sectorbend:', log)
                    self.assertNotIn('GeomSolids0002', log)
            # Start with coincident iron and bore. A smaller placed bore
            # restores the iron, and the new angle reverses the bend.
            model = model.replace('Radius=850', 'Radius=900').replace(
                'Radius=1150', 'Radius=1100').replace('ironHeight=140', 'ironHeight=80')
            model += 'place M z=0 angle=-90 fieldHeight=42\n' + WORLD
            x, _, z = arc(-1, 45)
            model += ('box test height=2 width=2 length=2 material=Vacuum\n'
                      f'place test x={x} y=30 z={z}\n')
            rows = self.probe(model, [arc(-1, 75), arc(1, 30), (x, 30, z)], kind)
            for row, by in zip(rows, (1, 0, 0)):
                self.check_row(row, [0, by, 0, 0, 0, 0])
            log = (self.work/kind/'model.in.log').read_text()
            self.assertIn(f"box 'test' intersects {kind}sectorbend 'M'", log)

    def test_invalid_angle(self):
        for angle in (0, -91, 91):
            log = self.invalid(bend(angle), str(angle))
            self.assertIn('0 < |angle| <= 90', log)

    def test_rolled_bend(self):
        # The roll is about the incoming beam. Check the world field, then
        # the exit and tangent of cornerarc by tracking to a local detector.
        roll = math.radians(30)
        c, s = math.cos(roll), math.sin(roll)
        for sign in (-1, 1):
            folder = self.folder(f'roll{sign}')
            x, _, z = arc(sign, 30)
            (folder/'probe.txt').write_text(point_file([(c*x, s*x, 1000+z)]))
            model = '''param histoFile="" worldMaterial=Vacuum maxStep=.1
param minStep=1e-5 deltaOneStep=1e-6 deltaIntersection=1e-6 epsMin=1e-9 epsMax=1e-7
physics FTFP_BERT doStochastics=0
beam gaussian particle=proton meanMomentum=299.792458 nEvents=1 beamZ=500
''' + bend(sign*60, f'DipoleField={-sign} fringe=0') + f'''place M z=1000 rotation=Z30
cornerarc z=1000 centerRadius=1000 angle={sign*60} rotation=Z30
virtualdetector D width=400 height=200 length=1 format=ascii coordinates=local filename=hit.txt
place D z=$Zcl+100.5
probefield inputFile=probe.txt outputFile=field.txt
'''
            (folder/'roll.in').write_text(model)
            log = launch(folder, 'roll.in')
            self.assertIn('Total geometry errors = 0', log)
            field, = values(folder/'field.txt')
            self.check_row(field[4:], [sign*s, -sign*c, 0, 0, 0, 0])
            hit, = values(folder/'hit.txt')
            self.check_row(hit[:6], [0, 0, -.5, 0, 0, 299.792458], atol=.001)

    def test_tracking(self):
        fields, (outside, inside) = run_sector(self.work)
        self.assertEqual([row[5] for row in fields], [1, 0, 0, 1, 0])
        p = 299.792458
        self.check_row(outside, [1, 1900, 600, 0, p, 0], atol=1e-5, rtol=0)
        self.check_row(inside, [2, 100+1000*(math.sqrt(.99)-1), 1500,
                              -.1*p, p*math.sqrt(.99), 1], atol=.0002, rtol=0)

    def test_short_fringe_warning(self):
        # Keep the nearest-end model. Check the diagnostic on either bend
        # sense where the derivative at the midpoint is appreciable.
        for angle in (1, -1, 60):
            model = bend(angle, 'DipoleField=1 fringe=1 fringeFactor=1.25')
            points = [arc(1 if angle > 0 else -1, abs(angle)/2 + da, y=20)
                      for da in (-1e-6, 1e-6)]
            rows = self.probe(model+'place M z=0\n'+WORLD, points, str(angle))
            log = (self.work/str(angle)/'model.in.log').read_text()
            self.assertEqual('Overlapping end fields' in log, abs(angle) == 1)
            self.assertEqual(abs(rows[0][2]-rows[1][2]) > .20, abs(angle) == 1)

    def test_flush_placement(self):
        # The cutting solid extends beyond the iron. A placed physical
        # aperture must still stop exactly at each pole face.
        for kind, strength in [('generic', 'DipoleField=1'), ('ideal', 'By=1')]:
            for angle in (30, -30):
                sign = 1 if angle > 0 else -1
                x, _, z = arc(sign, 30, ds=.5)
                model = (bend(angle, strength, kind)+'place M z=0\n'+WORLD+
                         'box adjacent width=40 height=20 length=1 material=Vacuum\n'
                         'place adjacent z=-.5\n'
                         f'place adjacent rotation=Y{angle} x={x} z={z}\n')
                name = kind+str(angle)
                self.probe(model, [arc(sign, 15)], name)
                log = (self.work/name/'model.in.log').read_text()
                self.assertIn('Total geometry errors = 0 ', log)
                self.assertNotIn('GeomVol1002', log)

    def test_common_face(self):
        for kind, strength in [('ideal', 'By'), ('generic', 'DipoleField')]:
            for sign in (-1, 1):
                # Both fields point along +y. At the seam the downstream
                # sector supplies the whole field even at the radial edges.
                a = 75
                name = f'{kind}{sign}'
                model = (bend(sign*a, strength+'=1', kind) +
                         bend(sign*10, strength+'=2', kind).replace(' M ', ' N ') +
                         'place M z=0\n' +
                         f'cornerarc z=0 centerRadius=1000 angle={sign*a}\n' +
                         'place N z=$Zcl\n')
                points = [arc(sign, a, r=r, ds=d) for r in (900, 1000, 1100)
                          for d in (-1e-5, 0, 1e-5)]
                rows = self.probe(model, points, name)
                for row, by in zip(rows, (1, 2, 2)*3):
                    self.check_row(row, [0, by, 0, 0, 0, 0])
                log = (self.work/name/'model.in.log').read_text()
                self.assertIn('Total geometry errors = 0 ', log)
                self.assertNotIn('GeomVol1002', log)

    def test_distant_placement(self):
        # A decimal z near one kilometre loses more absolute precision
        # in translation than a calculation local to a one-metre bend.
        for origin in (0, 1_000_000):
            for sign in (-1, 1):
                model = (bend(30*sign)+'place M z='+str(origin)+'\n'+WORLD)
                points, targets = [], []
                for r in (900, 1000.2, 1100):
                    for d in (-1e-4, 0, 1e-4):
                        x, y, z = arc(sign, 30, r)
                        # Shift the azimuth slightly on the same circle.
                        if d:
                            x, y, z = arc(sign, 30+math.degrees(d/r), r)
                        points.append((x, y, z+origin))
                        targets.append(int(d < 0))
                    x, y, z = arc(sign, 15, r)
                    points.append((x, y, z+origin))
                    targets.append(1)
                rows = self.probe(model, points, f'{sign}-{origin}')
                for p, row, by in zip(points, rows, targets):
                    with self.subTest(point=p):
                        self.check_row(row, [0, by, 0, 0, 0, 0])

    def test_small_angle(self):
        # At a radius of 100 km a 0.5 mdeg bend still has an arc length
        # of 873 mm. Its exit and tangent determine the next placement.
        radius, a = 1e8, math.radians(.0005)
        for sign in (1, -1):
            model = (bend(sign*.0005, 'DipoleField=1')
                     .replace('fieldCenterRadius=1000', f'fieldCenterRadius={radius}')
                     .replace('fieldInnerRadius=900', f'fieldInnerRadius={radius-100}')
                     .replace('fieldOuterRadius=1100', f'fieldOuterRadius={radius+100}')
                     .replace('ironHeight=140', 'ironHeight=0'))
            model += (f'place M z=0\ncornerarc z=0 centerRadius={radius} angle={sign*.0005}\n'
                      'box next width=10 height=10 length=2000 material=Vacuum\n'
                      'place next z=$Zcl+1000\nsurvey file=survey.txt\n')
            x = sign*radius*2*math.sin(a/2)**2
            z = radius*math.sin(a)
            rows = self.probe(model, [(x, 0, z-.01), (x, 0, z+.01)], str(sign))
            for row, by in zip(rows, (1, 0)):
                self.check_row(row, [0, by, 0, 0, 0, 0])
            survey = (self.work/str(sign)/'survey.txt').read_text()
            line, = [r for r in survey.splitlines() if r.startswith('box next ')]
            self.check_row(list(map(float, line.split()[2:])),
                           [x, 0, z, x+2000*sign*math.sin(a), 0, z+2000*math.cos(a)],
                           atol=.00051, rtol=0)

    def test_long_fringe_scale(self):
        # Deliberately large scale to test the cutoff in units of depth.
        # The nearest-end approximation is unsuitable for the field inside.
        model = bend(60, 'DipoleField=1 fringe=1 fringeFactor=100')+'place M z=0\n'
        model += WORLD.replace('z=2500', 'z=24000')
        points = [(0, 0, -d) for d in (8000, 10000, 16000, 20000)]
        rows = self.probe(model, points)
        for row, by in zip(rows, (enge(1), enge(1.25), enge(2), 0)):
            self.check_row(row, [0, by, 0, 0, 0, 0])

    def test_longitudinal_extent(self):
        model = bend(60, 'SolenoidalField=1 fringe=1') + 'place M z=0\n' + WORLD
        rows = self.probe(model, [(0, 0, -20), arc(1, 60, ds=20), arc(1, 30)])
        self.check_row(rows[0], [0]*6)
        self.check_row(rows[1], [0]*6)
        self.check_row(rows[2], [.5, 0, math.sqrt(.75), 0, 0, 0])
        self.assertIn('Solenoidal hard edges', (self.work/'run/model.in.log').read_text())
        # Within roundoff of a pole face retain the same circular metric.
        points = [(50, 0, z) for z in (-1e-14, 0, 1e-14)]
        model = bend(60, 'SolenoidalField=1')+'place M z=0\n'+WORLD
        for row in self.probe(model, points, 'edge'):
            self.check_row(row, [0, 0, 1.052625, 0, 0, 0])
