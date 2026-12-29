# Validation of the command-line distribution

The [reproduction instructions](../checks/README.md) distinguish the sector study, the new integration tests and the regression suite supplied with G4beamline. Results are for Linux x86-64. They describe simulations of specified fields. They do not establish the accuracy of a model of any one physical magnet or beam line.

## Sector field and tracking

The comparison changes only `BLCMDgenericsectorbend.cc` in the same Geant4 11.5.0 build. The starting file and the [two edits of 2023](https://groups.google.com/a/muonsinc.com/g/g4beamline/c/_0FSG56xpIw) are checked by digest. The third implementation is the present revision. The field radius is 1 m, the radial aperture 0.9 to 1.1 m, and the full height 80 mm. For the hard-edge calculation the 10 mm square mesh contains 52,800 points per plane. The negative-bend window is the reflection of the positive one in x = 0.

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

The 3.08 driver omits 093 and 096 because it marks `reweightprocess` and `emfactor` inoperative. Test 097 additionally requires MPI. In the build-only comparison, 006, 019, 062, 097, 101 and 111 fail. Five of these have the following signatures independent of the sector examples.

| Test | Observation with Geant4 11.5.0 |
|---|---|
| 006 | The third entry in the decay summary is −0.0520 against 3.10979 with tolerance 2. |
| 019 | The stepping log has extra lines printed with zero step length at 400, 700 and 1200 mm. |
| 062 | The eighth summary entry is 347.887 against 370.277 with tolerance 20. |
| 101 | The energy deposit in the ninth line is 30.7155 against 30.6804. |
| 111 | The Pu-238 example gives no decay records at the current default lifetime threshold. Changing the [radioactive-decay time threshold](https://geant4.web.cern.ch/documentation/pipelines/master/plg_html/PhysicsListGuide/hadronic/ui-commands.html) in an isolated run gave 512 records. The release leaves the physics default in place. |

The original comparison for test 097 checks a subset of the quantities. The additional `compare_mpi.py` check compares all twelve columns and row multiplicities. With 10,000 incident particles it found 10,628 detector records in both serial and four-rank runs and no unmatched records.
