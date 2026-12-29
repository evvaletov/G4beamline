# G4beamline sector magnets. Field and tracking data

Eremey Valetov, 2026

The three directories contain results for the original `genericsectorbend`
routine in [3.08](3.08/), our [2023 modification](2023/) and the corrected
routine in [3.08-EV](3.08-EV/). In the comparison with Geant4 11.5.0 only the
sector routine changes. The [source, input files and run instructions](https://github.com/evvaletov/G4beamline/tree/f2daba01f351722011a061ea88ef5bbfd718742f/checks)
include the procedure for restoring each earlier routine.

## Summary tables

| Table | Quantity |
|---|---|
| [Field counts](field-counts.csv) | Number of points with nonzero vertical field in each of two planes at each bend sign. Each plane has 52,800 points. |
| [Hard-edge tracking](hard-edge-tracking.csv) | Global horizontal coordinate and momentum at z = 1500 mm for six maximum steps, with the analytical values. |
| [Tracking with fringes](fringe-tracking.csv) | Local transverse detector readings in mm, rounded from the six significant digits of the tracking output to 0.001 mm. |

All magnets have a reference radius of 1000 mm, inner and outer field radii
of 900 and 1100 mm, a full aperture height of 80 mm and an entrance at
z = 1000 mm. The protons start parallel to +z with a momentum of
299.792458 MeV/c. The suffixes `mm`, `deg`, `T` and `MeVc` denote mm,
degrees, tesla and MeV/c.

## Opposite-sector test

For the +60° magnet the vertical field is +1 T and the fringes are off.
The two initial points (x, y, z) in mm are A = (1900, 0, 500) and
B = (100, 0, 1400). The field bends the protons towards negative x.

- `field.csv.gz` contains the field at the centres of 10 mm squares at y = 0
  and 41 mm. The window spans −200 to 2200 mm in x and −100 to 2100 mm in z.
  The region column identifies the nominal sector, the plane above it, the
  opposite sector, the strip and the exterior. The field column records the
  computed value for that version.
- `tracking.csv` gives global coordinates and momenta, analytical values
  and differences (tracking minus calculation). Event 1 starts at A and is
  sampled at z = 600 and 1500 mm. Event 2 starts at B and is sampled at
  z = 1500 mm. The additional `tracking-11.0.2.csv` files for 3.08 and
  3.08-EV give the corresponding Geant4 11.0.2 results.
- `sample.csv` gives the track from A every 100 mm in z at a maximum
  step of 0.25 mm. Subtract 1900 mm from x for the displacement.

## Passage through the bend

The entrance point of the track is (0, 0, 500) mm. The field strength
is −sgn(θ) T for signed bend angle θ. The maximum tracking step is 0.1 mm.
The detector entrance is normal to the outgoing tangent 100 mm beyond
the magnet. Its local x axis is (cos θ, 0, −sin θ).

- `survey.csv` covers both signs of 30°, 60° and 90°, with the yoke and
  a 400 mm wide detector. The fringe flag is 0 for a hard edge and 1 for
  the Enge field. The window is reflected in x for negative bends.
  `nonzero_By` counts nonzero vertical fields. `bad` counts samples
  differing from the specified field by more than 5.1 × 10⁻⁷ T in any
  magnetic component. The largest component difference is given for
  each plane. The projected coordinates use separately recorded global
  values of limited precision. A row with zero hits and `nan` reports
  no recorded crossing.
- `crossings.csv` uses fringes, vacuum in place of the yoke and a
  2 m wide detector. The first pair of readings gives local transverse
  position and momentum. The next pair gives the independent DOP853
  integration. Differences are tracking minus integration. The final
  pair gives the change in that integration from a maximum step of 4 mm
  to 1 mm.
- `profile.csv` and `displacement.csv` refer to the −60° bend in vacuum.
  In both files `s_mm` denotes the station along the reference arc and
  its tangents measured from the entrance. The field is sampled on this
  reference curve at 1 mm intervals. Displacements are measured normal
  to it. The track and the independent orbit are interpolated at common
  stations. The last tracking value is the local detector reading.

The data are plain CSV, with gzip compression for the field grids.
Run `sha256sum -c SHA256SUMS` in this directory to check the files.
