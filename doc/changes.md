# Changes to G4beamline 3.08

This is an independent distribution by Eremey Valetov. Dates below give the earliest version identified for each change. The numerical examples use the current implementation. [Build instructions](../README.md) and [reproduction instructions](../checks/README.md) are available separately.

## Sector bending magnets

Users [reported](https://groups.google.com/a/muonsinc.com/g/g4beamline/c/rV6yI1UKhJM) an extra magnetic field on the far side of the centre of curvature. The ratio used in the inverse tangent in `genericsectorbend` is the same for two diametrically opposite points. A separate entrance test also admits a strip outside the magnet. A [suggestion by V. Rodin](https://groups.google.com/a/muonsinc.com/g/g4beamline/c/sSAlT6Zad98) led to the [two changes shared by E. Valetov in April 2023](https://groups.google.com/a/muonsinc.com/g/g4beamline/c/_0FSG56xpIw). Those changes suffice for the positive hard-edge example in the median plane. For the negative bend the extra field remains, and the entrance plane and entrance fringe are lost. Neither implementation limits the field height in the body.

### Coordinates and faces, 2026

In the element frame the origin is the centre of the entrance face, the incident direction is +z and y is vertical. A positive bend goes towards +x. The angle is given in degrees with `0 < |angle| <= 90`. The dimensions and angle must be resolvable by Geant4. In the following formulae the absolute angle β is in radians, σ is the sign of the angle, R is `fieldCenterRadius`, a and b are the inner and outer field radii, and h is the full `fieldHeight`.

```text
u = R - σ x                v = z
ρ = hypot(u,v)             w = v cos β - u sin β
```

For both `idealsectorbend` and `genericsectorbend` the hard-edge field occupies

```text
a ≤ ρ ≤ b       |y| ≤ h/2       v ≥ 0       w < 0 .
```

The entrance owns a common face. The exit is excluded so that adjoining hard edges do not give twice the field. A roundoff allowance accounts for the field radii and the global position of the magnet. The radial and height limits apply for both signs. The field, the Geant4 solids and the survey all follow the rotation of the element and any enclosing volume.

The physical aperture spans the specified angle. A full annulus cuts the bore from the iron without extending the aperture past the pole faces. The geometry test now samples both aperture and yoke. With `openAperture=1` on an ideal bend, only the iron is placed. The aperture field remains active. An element-specific `maxStep` cannot limit tracking in a volume that is absent. For adjacent magnets check the global step and integration parameters as well.

As in 3.08, the aperture and iron share the placed element name. A command such as `totalenergy volumes=M` can therefore return two rows for M, in placement order. In a Geant4 extension, distinguish these volumes by their placement pointers. A lookup by name alone cannot distinguish the two parts.

Place `cornerarc` after the sector when using centreline coordinates. For a bend rolled about the incoming beam, give the sector placement and `cornerarc` the same Z rotation. Use `z=$Zcl` for an element beginning at the end of the centreline arc. The three corner rotations and the final station now retain double precision. Small bends use the series for the angle between the chords. A nonzero rotation is retained in the coordinate transformation even below the former threshold of 10 nanoradians.

### Fringe field and multipoles

In `genericsectorbend` the reference path is an arc between the faces and a straight tangent outside each face. On the incoming tangent the transverse radius is u. On the outgoing tangent it is u cos β + v sin β. The station along this path is v before the entrance, R atan2(v,u) inside and Rβ + w beyond the exit. The length Rβ is positive for both signs of bending.

With `fringe=1` the argument of the Enge function is the outward distance along this path from the closer end, divided by `fringeFactor * fieldHeight`. The exterior cutoff is the first tenth of a fringe depth at which both envelopes fall below 1e-4. The dipole uses the bend coefficients and higher multipoles use the quadrupole coefficients as in 3.08. The longitudinal derivatives now include the sign at the entrance and act on the unattenuated strength.

The transverse variable in the multipole expansion is **inward** for either bend. It equals R minus the transverse radius. The metric factor along the arc is 1 − x_inward/R. It is one on a tangent. The expansion retains terms through degree three. The [independent calculation](../checks/sector/harmonics.py) reconstructs the field from a scalar potential instead of copying the component formulae.

This model has limits. The nearer-end approximation can reverse the longitudinal derivative at the middle of a short magnet. A change of curvature at a face can give a jump away from the reference orbit. It can occur at degree two off the median plane. With a skew quadrupole, the cubic longitudinal term can change even in the median plane. `SolenoidalField` has hard ends. The polynomial is a local expansion, and the aperture and exterior cutoff truncate it. For overlapping ends or a continuous three-dimensional fringe use a suitable field map. The checks here do not establish the field of a particular physical magnet.

### Tracking through a hard edge

For the through-bend examples the following settings resolve the faces. Distances are in millimetres.

```text
param maxStep=0.1 minStep=1e-5 deltaOneStep=1e-6 deltaIntersection=1e-6 epsMin=1e-9 epsMax=1e-7
```

The sector commands do not change global tracking parameters. The common Geant4 interface uses `epsMax=0.01` for Geant4 11.2 or later and retains the earlier 3.08 value of `0.05` for older versions. Moving a physical boundary can change the steps taken by Geant4. A small maximum step alone does not establish accuracy. Compare the quantities of interest with a finer calculation. The [step study](validation.md) gives an example for which the error is nonmonotone in the step size.

## Cylindrical maps

The 2023 reader added seven-column data with an azimuthal magnetic field. In 2026 the reader and writer were extended to handle declared point layouts, component arrays, reflection and resampling with `printfield`. Lengths are in mm, magnetic fields in T, electric fields in MV/m and time in ns.

| Point command | Values on each row |
|---|---|
| `data`, original convention | `R Z Br [Bz [Er [Ez]]]` |
| `data`, seven entries | `R Z Br Bz Bphi Er Ez` |
| `data columns=R,Z,Br,Bz,Bphi` | `R Z Br Bz Bphi` |
| `data columns=R,Z,Br,Bz,Bphi,Er,Ez` | `R Z Br Bz Bphi Er Ez` |

A fifth entry in an undeclared five-column file is **Er**. For Bphi alone use a declared layout, a `Bphi` array or seven columns with zeros for the electric field. Do not mix layouts within a point section. Use the following guard when exchanging files. It makes an unmodified 3.08 reader stop before it can silently take the azimuthal field for an electric field.

```text
cylinder nR=2 nZ=2 dR=20 dZ=20 Z0=0
require Bphi
data columns=R,Z,Br,Bz,Bphi
0   0   0 0 0
20  0   0 0 0.06
0   20  0 0 0
20  20  0 0 0.06
```

For an array, replace the point command and rows by

```text
Bphi
0 0.06
0 0.06
```

Each row is at fixed z with radius varying fastest. `extendZ flip=Bphi,Er` reflects about z = 0 and reverses the signs of the indicated components. For r > 0, the magnetic field in the local Cartesian frame is

```text
Bx = (Br x - Bphi y)/r
By = (Br y + Bphi x)/r .
```

For a regular axisymmetric field set Br, Bphi and Er to zero on the axis. The software uses the meridian φ = 0 there. At (0,10,10) mm the example gives Bx = −0.03 T. [The seven-column example](../checks/azimuthal) intentionally exercises the original 2023 input without the guard. A resampled map with Bphi includes the guard automatically.

### Cartesian maps and common behaviour

In 3.08 the Cartesian reader recognised field-component names but reported separate array input as unimplemented. This was also encountered in a [user report on an RF device](https://groups.google.com/a/muonsinc.com/g/g4beamline/c/ck7b3f1SvJM). Since 2026, `grid` accepts separate `Bx`, `By`, `Bz`, `Ex`, `Ey` and `Ez` blocks. Write nZ consecutive planes, each with nY rows of nX numbers, x varying fastest. Missing components are zero. Use either blocks or point data. A reflected map is reflected about the coordinate origin even when the first mesh point is elsewhere.

Interpolation requires at least two distinct points along each mesh axis. The lower face is included and the upper face is excluded. For a field that must be sampled up to a particular location, extend the input mesh past that location. Components are stored in single precision. The file writer keeps enough significant digits for a round trip. `printfield` can write a single plane for inspection. Its map is a spatial sample at t = 0. It does not recover a time law or infer axial symmetry. For cylindrical output it samples the positive x meridian. It refuses to overwrite an existing map.

## Expressions, RF and tracking

- D. Arseneau [reported](https://groups.google.com/a/muonsinc.com/g/g4beamline/c/VndYNPlhB68) the exponent problem in 2020. The 2026 version passes expressions directly to CLHEP. For example `2*-1.03e-03` gives −0.00206.
- A [workaround for nested conditionals](https://groups.google.com/a/muonsinc.com/g/g4beamline/c/VDRe8RI_xYY) was shared in 2021. The 2026 change prevents an `elseif` in a skipped inner block from selecting an outer branch.
- The 2026 RF changes handle a fixed gradient and time offset in `rfdevice`. Automatic phasing still needs a timing particle. Failure to read a field map is reported during input.
- A [2020 report](https://groups.google.com/a/muonsinc.com/g/g4beamline/c/DkYPPogfJrQ) identified repeated rotation of the same polarisation vector. In 2026 the beam command was changed to rotate a copy for each track. An omitted spin uses the beam setting, while an explicit zero is retained. Nonfinite data and invalid integer identifiers are diagnosed before conversion. A massive particle can start at rest.
- In 2026 `virtualdetector` was corrected to include the parent placement in local coordinates. Multiple ROOT trees sharing an output file are finished before the file is closed. A ROOT write failure is reported.

## MPI and build changes

The [single-rank workaround of 2020](https://groups.google.com/a/muonsinc.com/g/g4beamline/c/VfEcEK7wUus) was first used with 3.06 and [transferred to 3.08 in 2023](https://groups.google.com/a/muonsinc.com/g/g4beamline/c/YWJ-1125MJU). A one-rank MPI launch now finalises MPI and follows the ordinary serial path.

In the 2026 implementation rank zero reads the beam and distributes tracks. Keep the records of one event together in the input. Consecutive records with the same event number are sent to the same worker even if they span several messages. The worker retains the transferred direction and statistical weight. Weighted profiles reduce 24 explicitly stored numbers. The order of output records can differ between runs. `MPI_WorkerOutput=0` on the command line suppresses worker logs from startup. The same setting in an input deck applies once the deck has been read. A failed dispatcher must terminate the job instead of leaving workers waiting for more tracks.

A 2023 change to `list` adapted case-insensitive comparison to Geant4 string utilities. The other build adaptations date from 2026. See the [build matrix](validation.md) for the configurations actually exercised.
