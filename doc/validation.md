# Validation of the command-line distribution

The [reproduction instructions](../checks/README.md) distinguish the sector study, the new integration tests and the regression suite supplied with G4beamline. Results are for Linux x86-64. They describe simulations of specified fields. They do not establish the accuracy of a model of any one physical magnet or beam line.

## Sector field and tracking

The comparison changes only `BLCMDgenericsectorbend.cc` in the same Geant4 11.5.0 build. The starting file and the [two edits of 2023](https://groups.google.com/a/muonsinc.com/g/g4beamline/c/_0FSG56xpIw) are checked by digest. The rows labelled “Revised” use the sector field calculation in G4beamline 3.08-EV. The field radius is 1 m, the radial aperture 0.9 to 1.1 m, and the full height 80 mm. For the hard-edge calculation the 10 mm square mesh contains 52,800 points per plane. The negative-bend window is the reflection of the positive one in x = 0.

| Nonzero samples | +60°, y = 0 | +60°, y = 41 mm | −60°, y = 0 | −60°, y = 41 mm |
|---|---:|---:|---:|---:|
| 3.08 | 6392 | 6392 | 6392 | 6392 |
| 2023 | 2096 | 2096 | 6392 | 6392 |
| Revised | 2096 | 0 | 2096 | 0 |

The counts in the two negative-bend columns of the first two rows agree on this mesh. The mesh misses the entrance plane itself. The 2023 change rejects that plane for a negative bend and also suppresses its entrance fringe.

For a proton of rigidity 1 T m starting at (1900,0,500) mm along +z, the original +60° sector with a vertical field of +1 T gives a spurious deflection. The analytic trajectory crosses the inner radius after advancing 256.701873 mm in z. It reaches x = 1669.069145 mm at z = 1500 mm. At a 0.25 mm maximum step, the tracked value is 1669.06902 mm. Both the 2023 change and the present revision give x = 1900 mm at that plane.

For through-bend tracking the proton starts at (0,0,500) mm and the field polarity is reversed together with the bend angle. With fringes, the following are local transverse coordinates in mm at a detector 100 mm beyond the exit. The yoke is replaced by vacuum and the detector is 2 m wide to include large excursions. The positive transverse direction points inwards for positive angles and outwards for negative angles.

| Bend | 3.08 | 2023 | Revised |
|---|---:|---:|---:|
| +30° | −0.206 | −0.206 | −0.206 |
| +60° | −0.790 | −0.790 | −0.790 |
| +90° | −2.797 | −2.797 | −1.549 |
| −30° | 59.336 | 74.318 | 0.206 |
| −60° | 211.495 | 240.251 | 0.790 |
| −90° | 514.336 | 561.813 | 1.549 |

All 18 crossings agree with independent median-plane integration within 0.0005 mm and 0.0005 MeV/c at the precision of the printed records. The separate 400 mm detector calculation keeps the iron. In that calculation the two earlier versions have no hit at −60° and −90° with fringes. A missing hit must not be treated as zero displacement.

## Integration sensitivity and reference records

The original ideal-sector aperture extended by 0.1 mm at each end along the centre radius. Its extension can overlap a neighbouring element. Removing the extension changes the geometry steps across a discontinuous field. Test 105 gives a quantitative example. A 200 MeV/c positive muon crosses a 45° magnet with By = −0.6 T and design radius 1 m. The centreline x at station 1500 mm calculated by a circle followed by a drift is −73.791603 mm.

| Maximum step (mm) | Original geometry, defaults | Revised geometry, defaults | Revised, tighter controls |
|---:|---:|---:|---:|
| 100 | −73.7841 | −73.6927 | −73.7916 |
| 10 | −74.6338 | −72.9694 | −73.7916 |
| 1 | −73.7801 | −73.7099 | −73.7916 |
| 0.25 | −73.7794 | −73.7712 | −73.7915 |
| 0.1 | −73.8001 | −73.7834 | −73.7915 |
| 0.01 | −73.7924 | −73.7924 | −73.7917 |

All three columns give x in mm. The defaults are those of the Geant4 11.5.0 build, varying only `maxStep`. The last column uses the five [tighter controls](changes.md#tracking-through-a-hard-edge) in addition. Neither geometry is uniformly more accurate at loose tolerances. At 10 mm the old regression reference itself is 0.842 mm from the analytic result.

Four tests therefore distinguish changes of reference data from changes of geometry. No comparison tolerance was enlarged.

| Test | Integration and reference |
|---|---|
| 047 | Six bends, with successive pole faces in contact. Use a 1 mm maximum step. Retain all nine original reference tracks. Check them separately against analytic orbits. |
| 048 | Use a 0.25 mm step. Reproduce the three updated coordinate files with the original sector code. Retain the original profile. |
| 105 | Use a 1 mm step. Compute all four reference records from the analytic circle and drift. |
| 106 | Use a 1 mm step. Retain the original global and centreline survey. Reproduce the reference-coordinate block with the original sector code and a 0.25 mm step. |

The original test files remain available in the [3.08 import](https://github.com/evvaletov/G4beamline/tree/9759bbff3d9b608198d528ba8b1b2e303d760dd8/test). To reproduce the controls use the [build-only commit](https://github.com/evvaletov/G4beamline/tree/358b17b0dd75aaf8a7b3ea09eea095a3b421781e). It contains changes needed by current libraries, including Geant4 dataset selection and the upper epsilon setting.

## Regression scope

For the Geant4 11.5.0 comparison the compiler was GCC 14.4.1. The principal build used ROOT 6.42.02, Open MPI 5.0.0, GSL and FFTW. Both revised and historical suites must be read together with the integration study above.

| Program | Test files | Passed | Omitted | Failed |
|---|---|---:|---:|---:|
| Build-only 3.08 | 3.08 | 106 | 2 | 6 |
| Revised | 3.08 | 103 | 2 | 9 |
| Revised | Four updates described above | 107 | 2 | 5 |

All three rows use ROOT 6.42.02 and MPI. The last two rows used exactly the same executable. With the 3.08 test files, test 047 reached the iteration limit in the tune and tests 048, 105 and 106 differed from their recorded references. The tighter settings resolved the tune. For test 105, both geometries agree with the analytic x to 0.00011 mm at all six step limits with the tighter settings.

The 3.08 driver omits 093 and 096 because it marks `reweightprocess` and `emfactor` inoperative. Test 097 additionally requires MPI. In the build-only comparison, 006, 019, 062, 097, 101 and 111 fail. The revised program passes 097. For the remaining five, the detector file in 006, step log in 019, particle sample in 062, detector file in 101 and source file in 111 agree byte for byte with the build-only calculation. The failure signatures are as follows.

| Test | Observation with Geant4 11.5.0 |
|---|---|
| 006 | The third entry in the decay summary is −0.0520 against 3.10979 with tolerance 2. |
| 019 | The stepping log has extra lines printed with zero step length at 400, 700 and 1200 mm. |
| 062 | The eighth summary entry is 347.887 against 370.277 with tolerance 20. |
| 101 | The energy deposit in the ninth line is 30.7155 against 30.6804. |
| 111 | The Pu-238 example gives no decay records at the current default lifetime threshold. Changing the [radioactive-decay time threshold](https://geant4.web.cern.ch/documentation/pipelines/master/plg_html/PhysicsListGuide/hadronic/ui-commands.html) in an isolated run gave 512 records. The release leaves the physics default in place. |

The original comparison for test 097 checks a subset of the quantities. The additional `compare_mpi.py` check compares all twelve columns and row multiplicities. With 10,000 incident particles it found 10,628 detector records in both serial and four-rank runs and no unmatched records.

## Additional configurations

The following rows use the same Linux x86-64 sources with different libraries. The original 11.0.2 row uses the unmodified program and tests from the 3.08 archive. All revised rows use the four test adjustments described above.

| Program | Geant4 | ROOT | MPI | Passed | Omitted | Failed |
|---|---|---|---|---:|---:|---:|
| Revised | 11.5.0 | 6.40.06 | Off | 106 | 3 | 5 |
| Original 3.08 | 11.0.2 | Off | Off | 104 | 8 | 2 |
| Revised | 11.0.2 | Off | Off | 104 | 8 | 2 |

With ROOT 6.40.06 the same five tests failed as with 6.42.02. Test 097 was omitted in the serial build. The 11.0.2 comparison used GCC 8.5.0, C++17, GSL and FFTW. The local Geant4 package exports an Intel compiler flag. In the revised build a compiler launcher removed `-diag-disable=10441` for GCC. The original and revised programs gave the same pass, fail or omission status for each test. The failing tests were 052 and 053.

### Rectangular fields and a 90° change of coordinates

Tests 052 and 053 tune a constant vertical magnetic field and then a constant longitudinal electric field. The former uses `fieldexpr` and the latter a Cartesian `fieldmap`. Both use `cornerarc` to describe the change of coordinates. Neither uses a sector magnet. In both tests the 198 MeV/c muon reaches the detector at x = 22.0527 mm with the original settings in Geant4 11.0.2. The stored values are 20.84 and 20.74 mm, respectively. For the 202 MeV/c muon, the original and revised results in test 053 differ by 0.0954 mm, within the 0.2 mm comparison tolerance. The outputs of test 052 agree byte for byte.

An independent calculation gives x = 21.181639 mm for the 198 MeV/c muon. For initial momentum p in MeV/c the tuned reference radius is R = 500 mm at 200 MeV/c. The particle follows a circle of radius r = Rp/200 up to the plane of global x = R. There its transverse coordinate in the outgoing frame is `R − sqrt(2Rr − R²)` and its transverse momentum is `200 − p`. This momentum remains constant in the drifts and the accelerating gap. The drift lengths are `1000 − πR/2` and 499.5 mm. Across the 1000 mm gap the total energy varies linearly with distance, by the energy difference between muons of momenta 225 and 200 MeV/c. Integrate transverse momentum divided by longitudinal momentum over these three intervals to obtain the final coordinate.

Keeping the 10 mm maximum step and using the five tighter controls gives 21.1815 mm for both revised calculations. The original program gives 21.1815 and 21.1816 mm. No changes were made to tests 052 and 053.

## Separate integration tests

The additional Python suite exercises the command-line programs and the installed libraries. It has 65 cases, including 27 for the sector magnets. It does not replace the 114 tests above.

| Geant4 | ROOT | MPI | Passed | Skipped | Failed |
|---|---|---|---:|---:|---:|
| 11.5.0 | 6.42.02 | Open MPI 5.0.0 | 65 | 0 | 0 |
| 11.5.0 | 6.40.06 | Off | 60 | 5 | 0 |

The five skips require MPI. A separate 11.5.0 build applied only the sector and placed-detector corrections, together with their tests, to the build-only revision. All 27 sector cases and the eight regression tests containing a sector command or `cornerarc` passed. The eight tests are 035, 047, 048, 052, 053, 099, 105 and 106.
