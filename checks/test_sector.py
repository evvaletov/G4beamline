# SPDX-License-Identifier: GPL-2.0-or-later
"""Analytic checks for sector geometry, vector rotation, fringes and tracking."""
from decimal import Decimal, localcontext
import math

from common import Model, launch, point_file, run_sector, values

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
        for angle in [30, -30, 60, -60, 90, -90]:
            with self.subTest(angle=angle):
                a, s = abs(angle), 1 if angle > 0 else -1
                good = [arc(s, q) for q in (0, .2*a, .5*a, .9*a, a)]
                good += [arc(s, .3*a, r=r) for r in (900, 1100)]
                bad = [(s*2000-x, y, -z) for x, y, z in good]
                bad += [arc(s, .4*a, r=r) for r in (899.9, 1100.1)]
                bad += [arc(s, .4*a, y=y) for y in (40.01, -40.01)]
                bad += [arc(s, a, ds=.01), arc(s, 0, ds=-.01)]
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

    def test_invalid_angle(self):
        for angle in (0, -91, 91):
            log = self.invalid(bend(angle), str(angle))
            self.assertIn('0 < |angle| <= 90', log)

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
