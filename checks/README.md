# Reproducing the numerical checks

Use a full Git checkout for the comparisons with earlier versions. Run these commands from its top directory after [building and installing](../README.md). Set `G4BL_DIR` to the absolute path of the build directory and `G4BL` to its `bin/g4bl`. Keep the same Geant4 data and ROOT environment for the comparisons. The Python programs use a new directory per calculation and refuse to overwrite earlier runs.

## Regression tests

The tests use Python 3.10 or later and the standard library. The ROOT file tests use `root-config` and a C++ compiler. Set `CXX` if needed. The MPI tests use `mpiexec` with up to four ranks. Set `MPIEXEC` to another launcher accepting `-n` if necessary. Enable only the features built into the executable.

```sh
export G4BL_DIR="$PWD/build"
export G4BL="$G4BL_DIR/bin/g4bl"
export PATH="$G4BL_DIR/bin:$PATH"
export G4BL_TEST_ROOT=1 G4BL_TEST_MPI=1
python3 -m unittest discover -v -s checks
work=$(mktemp -d)
python3 checks/compare_mpi.py "$work/mpi"
mkdir "$work/regression"
(cd "$work/regression" && g4bltest)
```

For a serial build omit `G4BL_TEST_MPI` and the `compare_mpi.py` command. Omit `G4BL_TEST_ROOT` if ROOT was disabled. A skipped check is reported separately. The upstream regression driver has known failures with some Geant4 versions. See [validation](../doc/validation.md). The additional tests have independent assertions.

- [Sector tests](test_sector.py) exercise the aperture, both faces, the physical iron, adjoining magnets, survey, rotations, placement overrides, field derivatives and orbits. [harmonics.py](sector/harmonics.py) computes the coefficients of a vacuum scalar potential. [orbits.py](sector/orbits.py) uses intersections with pole planes and straight drifts.
- [Map tests](test_maps.py) cover both layouts, three magnetic components in cylindrical maps, Cartesian electric and magnetic fields, reflection, time dependence, resampling, mesh boundaries and invalid input.
- [Runtime tests](test_runtime.py) cover expressions, RF settings, beam and detector coordinates, weighted profiles, ROOT trees, serial and parallel transport and error returns. [compare_mpi.py](compare_mpi.py) compares the multisets of full ASCII records for test 097. Repeated identical rows count separately.

## Field boundaries and particle tracking

The single-magnet [input file](sector/sector.g4bl) takes `step` in mm. The two protons have magnetic rigidity 1 T m. The uniform field points along +y. A proton initially parallel to +z therefore bends towards −x.

```sh
work=$(mktemp -d)
python3 checks/sector/study.py "$work/hard"
python3 checks/sector/survey.py "$work/scan"
python3 checks/sector/reference.py "$work/scan/survey.csv"
python3 checks/sector/fringes.py revised "$work/wide"
```

The survey uses NumPy. The independent integrations and the wide-detector runs use NumPy and SciPy. Figure generation also requires Matplotlib.

| Output | Calculation |
|---|---|
| `hard/field.csv` and `hard/tracking.csv` | Field of the +60° magnet on two planes, displacements and momenta at six step limits, compared with a uniform-field orbit and a drift. |
| `scan/survey.csv` | Both signs of 30°, 60° and 90°, with and without fringes. There are 52,800 points in each of two planes per case. The 400 mm detector is 100 mm beyond the exit. Its local reading is checked against a separate global reading. |
| `wide/crossings.csv` | Vacuum in place of the yoke and a 2 m wide detector. The last four columns give tracking minus independent DOP853 integration and the change under refinement of that integration. |
| `wide/profile.csv` and `wide/displacement.csv` | Median-plane field along the −60° reference curve and proton displacement from it. The final symbol uses the local detector coordinate. |

The through-bend runs use dipole strength −sgn(θ) T. They use the integration settings in [changes.md](../doc/changes.md). They are separate from the opposite-sector example, which uses +1 T for a positive bend.

### Isolating the 2023 modification

The following commands prepare two **local** checkouts outside this working tree. They restore only `g4bl/BLCMDgenericsectorbend.cc` and verify it against a known SHA-256 digest. The 2023 routine is reconstructed by the two [published edits](https://groups.google.com/a/muonsinc.com/g/g4beamline/c/_0FSG56xpIw). Neither compilation uses the revised generic bend. Keep the Geant4, ROOT and MPI settings the same in all three builds.

```sh
# Continue with the same work directory. G4 and ROOTSYS are library prefixes.
for version in 3.08 2023; do
    python3 checks/sector/prepare_reference.py "$version" "$work/src-$version" || exit 1
    b="$work/build-$version"
    cmake -S "$work/src-$version" -B "$b" -DCMAKE_PREFIX_PATH="$G4;$ROOTSYS" -DG4BL_MPI=ON || exit 1
    cmake --build "$b" --parallel 4 && cmake --install "$b" || exit 1
    (
        set -e
        export G4BL_DIR="$b" G4BL="$b/bin/g4bl"
        flag=--original
        if [ "$version" = 2023 ]; then flag=--early; fi
        python3 checks/sector/study.py "$work/hard-$version" "$flag"
        python3 checks/sector/survey.py "$work/scan-$version" --report-only
        python3 checks/sector/fringes.py "$version" "$work/wide-$version"
    ) || exit 1
done
python3 checks/sector/figure.py "$work/hard-3.08" "$work/hard" "$work/sector.pdf"
python3 checks/sector/fringe_figure.py "$work/wide-3.08" "$work/wide-2023" "$work/wide" "$work/fringes.pdf"
```

Use `--report-only` only for a historical implementation. It records the differences from the target and missed crossings. Run the revised survey without that option. The independent integration checks in `fringes.py` apply to all three implementations.

### Integration controls in the ideal-bend regressions

The build-only commit `358b17b` contains the 3.08 sector commands with the library interface adaptations. This is a different comparison from changing one generic-sector file. Build the commit in a separate clone.

```sh
git clone --no-hardlinks . "$work/control"
git -C "$work/control" checkout --detach 358b17b0dd75aaf8a7b3ea09eea095a3b421781e
b="$work/build-control"
cmake -S "$work/control" -B "$b" -DCMAKE_PREFIX_PATH="$G4;$ROOTSYS" -DG4BL_MPI=ON
cmake --build "$b" --parallel 4 && cmake --install "$b"
(
    set -e
    export G4BL_DIR="$b" G4BL="$b/bin/g4bl"
    python3 checks/sector/controls.py "$work/controls"
    python3 checks/sector/convergence.py "$work/old-steps"
)
python3 checks/sector/convergence.py "$work/new-steps"
```

[controls.py](sector/controls.py) compares the directives and particle files with 3.08, checks the analytic reference for test 105 and reproduces the updated coordinate records for tests 048 and 106 with the build-only executable. The exact text check uses the reference platform and library versions. [convergence.py](sector/convergence.py) runs the test 105 beam and geometry with the build-specific defaults and with tighter integration settings. Both runs on Geant4 11.5 use the same build adaptation for the default `epsMax`. It records all results, including large errors at the original settings.
