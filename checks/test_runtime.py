# SPDX-License-Identifier: GPL-2.0-or-later
"""End-to-end checks of evaluation, fixed RF timing, weighted profiles and ROOT."""
from math import cos, sin, sqrt
import os
import shlex
import subprocess
import unittest

from common import BASE, HERE, Model, launch, values

RF = """rfdevice C innerLength=40 innerRadius=50 frequency=.5 maxGradient=2 {timing} pipeThick=0 wallThick=0 collarThick=0 win1Thick=0 win2Thick=0 fieldMapFile=m.map
place C z=0
"""
RF_MAP = """grid nX=2 nY=2 nZ=2 X0=-10 Y0=-10 Z0=-10 dX=20 dY=20 dZ=20
Ex
1 1
1 1
1 1
1 1
By
2 2
2 2
2 2
2 2
"""


def particles(n):
    return [(20*sin(i), 10*cos(.7*i), 0, 4*sin(.17*i), 3*cos(.3*i),
             200+i % 7, 0, 2212, i, 1, 0, 1+i % 3) for i in range(1, n+1)]


def write_tracks(folder, tracks):
    header = '#BLTrackFile test\n#x y z Px Py Pz t PDGid EventID TrackID ParentID Weight\n'
    (folder/'tracks.txt').write_text(header + ''.join(
        ' '.join(f'{x:.15g}' for x in p) + '\n' for p in tracks))


class Runtime(Model):
    def test_ascii_tracks(self):
        # Each malformed value used to reach a cast or the particle gun.
        # Include a stopped proton followed by a moving one as a control.
        deck = '''param histoFile="" worldMaterial=Vacuum
physics FTFP_BERT doStochastics=0
beam ascii filename=tracks.txt
virtualdetector D radius=100 length=1 format=ascii filename=out.txt
place D z=100
'''
        track = [0, 0, 0, 0, 0, 200, 0, 2212, 1, 1, 0, 1]
        for case, (field, value) in enumerate(((4, float('nan')), (8, 2**31), (7, 13.5),
                                               (9, -1), (10, -2**31-1), (11, float('inf')),
                                               (7, 22), (7, 2212))):
            with self.subTest(field=field, value=value):
                folder = self.folder(f'input-{case}')
                bad = track.copy()
                bad[field] = value
                if value in (22, 2212):
                    bad[5] = 0
                control = track.copy()
                control[8] = 2
                write_tracks(folder, [bad, control])
                (folder/'p.in').write_text(deck)
                if value == 2212:
                    launch(folder, 'p.in')
                    row, = values(folder/'out.txt')
                    self.assertEqual(row[8], 2)
                    continue
                with self.assertRaises(AssertionError):
                    launch(folder, 'p.in')
                message = 'Invalid momentum' if value == 22 else 'Invalid BLTrackFile input'
                self.assertIn(message, (folder/'p.in.log').read_text())

    @unittest.skipUnless(os.getenv('G4BL_TEST_ROOT') == '1', 'requires a ROOT build')
    def test_invalid_root_tracks(self):
        self.root_fixture()
        for name in ('Fraction', 'Range', 'Negative', 'Nonfinite'):
            folder = self.folder(name)
            (folder/'read.in').write_text(f'''param histoFile="" worldMaterial=Vacuum
physics FTFP_BERT doStochastics=0
beam root filename=../inputs.root category=VirtualDetector name={name}
virtualdetector D radius=100 length=1 format=ascii filename=out.txt
place D z=100
''')
            with self.subTest(name=name):
                with self.assertRaises(AssertionError):
                    launch(folder, 'read.in')
                self.assertIn('Invalid Root input', (folder/'read.in.log').read_text())

    @unittest.skipUnless(os.getenv('G4BL_TEST_MPI') == '1', 'requires an MPI build')
    def test_multi_track_events(self):
        from collections import Counter
        # Start at event zero. Each event spans five messages. Compare the
        # stochastic interactions, weights and IDs, including secondaries.
        tracks = [(j-3, 0, 0, 0, 0, 240, 0, -13, i, j, 0, j*.25)
                  for i in range(30) for j in range(1, 6)]
        for n in (0, 3, 4):
            folder = self.folder(f'multi-{n}')
            write_tracks(folder, tracks)
            (folder/'multi.in').write_text('''param histoFile="" worldMaterial=Vacuum MPI_MaxTracksPerMsg=1
physics QGSP_BERT
beam ascii filename=tracks.txt renumber=0 firstEvent=0
box A height=500 width=500 length=15 material=Al
place A z=50
virtualdetector D height=500 width=500 length=1 format=ascii filename=out.txt
place D z=100
''')
            launch(folder, 'multi.in', 'MPI_WorkerOutput=0', ranks=n)
            self.assertFalse(list(folder.glob('rank*.out')))
            output = Counter(map(tuple, values(folder/'out.txt')))
            if not n:
                self.assertGreater(sum(output.values()), 100)
                self.assertEqual({r[9] for r in output if r[8] == r[10] == 0}, set(range(1, 6)))
                serial = output
            else:
                self.assertEqual(output, serial)

    def print_run(self, name, command, ranks=0, error=None):
        folder = self.folder(name)
        (folder/'print.in').write_text('''param histoFile="" worldMaterial=Vacuum MPI_MaxTracksPerMsg=1000
physics FTFP_BERT doStochastics=0
beam gaussian particle=proton nEvents=5201 sigmaX=0 sigmaY=0 sigmaXp=0 sigmaYp=0 beamZ=0 meanMomentum=200
virtualdetector D radius=100 length=1 format=ascii filename=out.txt
place D z=100
''' + command + '\n')
        if error:
            with self.assertRaises(AssertionError):
                launch(folder, 'print.in', ranks=ranks)
            log = (folder/'print.in.log').read_text()
            self.assertIn(error, log)
            self.assertNotIn('simulation complete', log)
        else:
            launch(folder, 'print.in', ranks=ranks)
        return folder

    def test_printfield_exit(self):
        ranks = (0, 3) if os.getenv('G4BL_TEST_MPI') == '1' else (0,)
        for n in ranks:
            with self.subTest(ranks=n):
                folder = self.print_run(f'print-{n}', 'printfield type=cylinder file=output.map '
                                        'nR=4 nZ=4 dR=5 dZ=5 Z0=0 exit=1', n)
                self.assertIn('cylinder', (folder/'output.map').read_text())
                self.assertEqual(values(folder/'out.txt'), [])

    @unittest.skipUnless(os.getenv('G4BL_TEST_MPI') == '1', 'requires an MPI build')
    def test_mpi_ascii_buffers(self):
        folder = self.print_run('burst', 'printf "%0128.0f" EventID z=99 file=print.txt', 3)
        self.assertEqual(sorted(int(x) for x in (folder/'print.txt').read_text().split()),
                         list(range(1, 5202)))
        self.assertEqual(len(values(folder/'out.txt')), 5201)
        self.print_run('bad-path', 'printf "%.0f" EventID z=99 file=missing/out.txt',
                       3, 'Cannot write ASCII file')
        self.print_run('bad-worker', 'printfield type=cylinder file=print.in '
                       'nR=4 nZ=4 dR=5 dZ=5 Z0=0', 3, 'Output failed')

    def test_signed_exponents(self):
        expr = """fieldexpr F height=10 width=10 length=10 Bx='2*-1.03e-03' By='2^-2' Bz='-2^2' Ex='(-2)^2' Ey='1--2' Ez='-(1+2)'
place F z=0"""
        row, = self.probe(expr, [(0, 0, 0)])
        self.check_row(row, [-.00206, .25, -4, 4, 3, -3])

    def test_skipped_elseif(self):
        code = """param b=0
if 0
  if 0
    param b=1
  elseif 1
    param b=2
  endif
elseif 1
  if 0
    param b=4
  elseif 1
    param b=3
  endif
else
  param b=5
endif
fieldexpr F height=10 width=10 length=10 By=$b
place F z=0"""
        row, = self.probe(code, [(0, 0, 0)])
        self.check_row(row, [0, 3, 0, 0, 0, 0])

    def test_detector_frame(self):
        # In each case the global detector centre is (20,0,100) mm.
        # The detector normal is tilted by 30 degrees relative to +z.
        vd = 'virtualdetector D width=100 height=100 length=1 format=ascii coordinates=local filename=d.txt\n'
        for i, (x, y, placement) in enumerate([
            (10, 0, vd+'place D rotation=Y30 x=20 z=100'),
            (20, -10, 'box P width=200 height=200 length=100 material=Vacuum\n' +
             vd+'place D rotation=Y30 parent=P y=10 z=10\nplace P rotation=Z90 x=30 z=90'),
        ]):
            folder = self.folder(f'detector-{i}')
            write_tracks(folder, [(x, y, 0, 0, 0, 200, 0, 2212, 1, 1, 0, 1)])
            (folder/'d.in').write_text('param histoFile="" worldMaterial=Vacuum\n'
                'physics FTFP_BERT doStochastics=0\nbeam ascii filename=tracks.txt\n'+placement+'\n')
            launch(folder, 'd.in')
            row, = values(folder/'d.txt')
            # Rotate the entering particle to the local frame at z' = -0.5 mm.
            c = sqrt(3)/2
            self.check_row(row[:6], [(-10+.25)/c, 0, -.5, -100, 0, 200*c],
                           atol=6.e-4, rtol=6.e-6)

    def test_fixed_rf(self):
        for i, settings in enumerate(('timeOffset=.25', 'timeOffset=.25 phaseAcc=0')):
            rows = self.probe(RF.format(timing=settings),
                              [(1, 0, 0, t) for t in (.25, .75, 1.25)],
                              str(i), **{'m.map': RF_MAP})
            for row, (by, ex) in zip(rows, [(0, 2), (-4, 0), (0, -2)]):
                self.check_row(row, [0, by, 0, ex, 0, 0])
        message = self.invalid(RF.format(timing='timeOffset=0 timeIncrement=.2'),
                               'conflict', **{'m.map': RF_MAP})
        self.assertIn('both timeOffset and timeIncrement', message)

    def test_auto_rf(self):
        folder = self.folder('no-reference')
        (folder/'m.map').write_text(RF_MAP)
        (folder/'auto.in').write_text(BASE+RF.format(timing='phaseAcc=0'))
        with self.assertRaises(AssertionError):
            launch(folder, 'auto.in')
        self.assertIn('has not determined everything', (folder/'auto.in.log').read_text())

    def profile(self, ranks, scale=1):
        tracks = [p[:-1]+(scale*p[-1],) for p in particles(257)]
        folder = self.folder(f'ranks-{ranks}-{scale}')
        write_tracks(folder, tracks)
        (folder/'p.in').write_text('''physics FTFP_BERT doStochastics=0
param histoFile="" worldMaterial=Vacuum
beam ascii filename=tracks.txt
box End height=500 width=500 length=1 kill=1
place End z=400
profile z=50,100,200 particle=proton file=profile.txt
probefield "0 0 10" inputFile="" outputFile=rank1.txt
''')
        log = launch(folder, 'p.in', ranks=ranks)
        if ranks == 1:
            self.assertIn('one MPI rank, running in serial mode', log)
        elif ranks:
            self.assertIn('MPI MODE rank=0 #ranks='+str(ranks), log)
            self.assertNotIn('Workers Contributed Data', log)
        probe, = values(folder/'rank1.txt')
        self.check_row(probe, [0, 0, 10, 0]+[0]*6)
        rows = values(folder/'profile.txt')
        self.assertEqual(len(rows), 3)
        total_weight = sum(t[-1] for t in tracks)
        def average(f):
            return sum(t[-1]*f(t) for t in tracks)/total_weight
        for row, z in zip(rows, (50, 100, 200)):
            want = [z, len(tracks)]
            for i in (0, 1):
                def coordinate(t):
                    return t[i]+z*t[i+3]/t[5]
                mean = average(coordinate)
                want += [mean, sqrt(average(lambda t: (coordinate(t)-mean)**2))]
            self.check_row(row[:6], want, atol=.00055)
            mean_p = average(lambda t: sqrt(sum(v*v for v in t[3:6])))
            self.assertAlmostEqual(row[-1], mean_p, delta=.051)
        return rows

    def test_serial_profile(self):
        rows = self.profile(0)
        self.assertEqual(rows, self.profile(0, 1e-15))

    @unittest.skipUnless(os.getenv('G4BL_TEST_MPI') == '1', 'requires an MPI build')
    def test_mpi(self):
        serial = self.profile(0)
        for n, scale in [(1, 1), (3, 1), (3, 1e-15)]:
            with self.subTest(ranks=n, scale=scale):
                for actual, want in zip(self.profile(n, scale), serial):
                    self.check_row(actual, want)

    @unittest.skipUnless(os.getenv('G4BL_TEST_ROOT') == '1', 'requires a ROOT build')
    def test_root(self):
        self.root_roundtrip(0)

    @unittest.skipUnless(os.getenv('G4BL_TEST_MPI') == os.getenv('G4BL_TEST_ROOT') == '1',
                         'requires MPI and ROOT')
    def test_mpi_root(self):
        self.root_roundtrip(3)

    def root_roundtrip(self, ranks):
        tracks = particles(17)
        write_tracks(self.work, tracks)
        (self.work/'write.in').write_text('''param histoFile=tracks worldMaterial=Vacuum
physics FTFP_BERT doStochastics=0
beam ascii filename=tracks.txt
virtualdetector D radius=150 length=1 format=root
place D z=100
''')
        launch(self.work, 'write.in', ranks=ranks)
        with (self.work/'tracks.root').open('rb') as f:
            self.assertEqual(f.read(4), b'root')
        (self.work/'read.in').write_text('''param histoFile="" worldMaterial=Vacuum
physics FTFP_BERT doStochastics=0
beam root filename=tracks.root category=VirtualDetector name=D
virtualdetector R radius=150 length=1 format=ascii filename=again.txt
place R z=200
''')
        launch(self.work, 'read.in', ranks=ranks)
        output = sorted(values(self.work/'again.txt'), key=lambda row: row[8])
        self.assertEqual(len(output), len(tracks))
        for row, track in zip(output, tracks):
            x, y, _, px, py, pz = track[:6]
            self.check_row(row[:6], [x+199.5*px/pz, y+199.5*py/pz, 199.5,
                                     px, py, pz], atol=.0001, rtol=6e-6)
            self.check_row(row[7:], track[7:])

    def test_spin_rotation(self):
        # A beam setting belongs to the source frame for every event.
        (self.work/'spin.in').write_text('''physics FTFP_BERT doStochastics=0 spinTracking=1
param histoFile="" worldMaterial=Vacuum
beam gaussian particle=proton beamZ=0 meanMomentum=200 nEvents=4 polarization=1,0,0 rotation=Z90
virtualdetector D width=100 height=100 length=1 format=asciiExtended filename=track.txt
place D z=30
''')
        launch(self.work, 'spin.in')
        rows = values(self.work/'track.txt')
        self.assertEqual(len(rows), 4)
        for row in rows:
            self.check_row(row[20:23], [0, 1, 0])

    def test_file_spin(self):
        # Exercise file spin, explicit zero and a short record in one beam.
        (self.work/'source.txt').write_text('''#BLTrackFile2 D
#x y z Px Py Pz t PDGid EventID TrackID ParentID Weight Bx By Bz Ex Ey Ez ProperTime PathLength PolX PolY PolZ InitX InitY InitZ InitT InitKE
0 0 0 0 0 250 0 2212 1 1 0 1 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0
0 0 0 0 0 250 0 2212 2 1 0 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
0 0 0 0 0 250 0 2212 3 1 0 1
0 0 0 0 0 250 0 2212 4 1 0 1 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0
''')
        (self.work/'input.in').write_text('''param histoFile="" worldMaterial=Vacuum
physics FTFP_BERT doStochastics=0 spinTracking=1
beam ascii filename=source.txt rotation=Z90 polarization=1,0,0
virtualdetector D width=100 height=100 length=1 format=asciiExtended filename=det.txt
place D z=100
''')
        launch(self.work, 'input.in')
        rows = values(self.work/'det.txt')
        self.assertEqual([r[8] for r in rows], [1, 2, 3, 4])
        for row, spin in zip(rows, ([0, 0, 1], [0, 0, 0], [0, 1, 0], [-1, 0, 0])):
            self.check_row(row[20:23], spin)

    def root_fixture(self, *args):
        flags = subprocess.check_output(['root-config', '--cflags', '--libs'], text=True)
        subprocess.run([*shlex.split(os.getenv('CXX', 'c++')), HERE/'root_fixture.cc',
                        *shlex.split(flags), '-o', 'root_fixture'], cwd=self.work,
                       check=True, timeout=100)
        subprocess.run(['./root_fixture', *args], cwd=self.work, check=True, timeout=60)

    @unittest.skipUnless(os.getenv('G4BL_TEST_ROOT') == '1', 'requires a ROOT build')
    def test_trace_root(self):
        (self.work/'trace.in').write_text('''param histoFile=traces worldMaterial=Vacuum
physics FTFP_BERT doStochastics=0
beam gaussian particle=proton beamZ=0 meanMomentum=200 nEvents=4
box marker height=1 width=1 length=1 material=Vacuum
place marker x=200 y=200 z=200
trace format=root nTrace=4 oneNTuple=0
''')
        launch(self.work, 'trace.in')
        self.root_fixture('traces.root')

    @unittest.skipUnless(os.getenv('G4BL_TEST_ROOT') == '1', 'requires a ROOT build')
    def test_polarisation_columns(self):
        self.root_fixture()
        for mask in range(8):
            folder = self.folder(f'D{mask}')
            (folder/'probe.in').write_text(f'''param histoFile="" worldMaterial=Vacuum
physics FTFP_BERT doStochastics=0 spinTracking=1
beam root filename=../inputs.root category=VirtualDetector name=D{mask}
virtualdetector R radius=150 length=1 format=asciiExtended filename=track.txt
place R z=200
''')
            with self.subTest(mask=mask):
                if mask not in (0, 7):
                    with self.assertRaises(AssertionError):
                        launch(folder, 'probe.in')
                    self.assertIn('Invalid Root input', (folder/'probe.in.log').read_text())
                else:
                    launch(folder, 'probe.in')
                    row, = values(folder/'track.txt')
                    want = [i/sqrt(14) for i in (1, 2, 3)] if mask else [0, 0, 0]
                    self.check_row(row[20:23], want)

    @unittest.skipUnless(os.name == 'posix' and os.getenv('G4BL_TEST_ROOT') == '1',
                         'requires POSIX file limits and ROOT')
    def test_root_write_error(self):
        # Limit the size of files created by the child process only. Send
        # its log to a pipe so the size limit only affects regular files.
        import resource
        import signal

        def small_file():
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            resource.setrlimit(resource.RLIMIT_FSIZE, (4096, 4096))

        (self.work/'limited.in').write_text('''param histoFile=limited worldMaterial=Vacuum
physics FTFP_BERT doStochastics=0
beam gaussian particle=proton nEvents=20 beamZ=0 meanMomentum=150
virtualdetector D radius=100 length=1 format=root
place D z=100
''')
        run = subprocess.run([os.getenv('G4BL', 'g4bl'), 'limited.in'], cwd=self.work,
                             preexec_fn=small_file, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, text=True, errors='replace', timeout=90)
        self.assertGreater(run.returncode, 0, run.stdout[-1200:])
        self.assertRegex(run.stdout, r'Cannot (write ROOT file|save NTuple|fill NTuple)')
        self.assertNotIn('NTuple wrote Root File', run.stdout)
        self.assertNotIn('simulation complete', run.stdout)

    @unittest.skipUnless(os.getenv('G4BL_TEST_MPI') == '1', 'requires an MPI build')
    def test_mpi_dispatch_failure(self):
        # A fatal error fetching the next event at the dispatcher used to
        # leave workers waiting indefinitely for a block of beam tracks.
        tracks = particles(13)
        tracks[-1] = (*tracks[-1][:7], -1000000123, *tracks[-1][8:])
        write_tracks(self.work, tracks)
        (self.work/'bad.in').write_text("""param histoFile="" worldMaterial=Vacuum MPI_MaxTracksPerMsg=1
physics FTFP_BERT doStochastics=0
beam ascii filename=tracks.txt
virtualdetector D radius=100 length=1 format=ascii filename=out.txt
place D z=100
""")
        with self.assertRaises(AssertionError):
            launch(self.work, 'bad.in', ranks=3)
        log = (self.work/'bad.in.log').read_text()
        self.assertIn('Anti-ions not supported', log)
        self.assertIn('simulation aborted on rank zero', log)
        self.assertNotIn('simulation complete', log)
