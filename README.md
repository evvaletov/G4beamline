# Corrections and extensions to G4beamline 3.08

This independent distribution by Eremey Valetov is based on [G4beamline](https://www.muonsinc.com/Website1/tiki-index.php?page=G4beamline) by Tom Roberts and collaborators at Muons, Inc. The changes address sector fields, field-map input and output, expression evaluation, tracking and parallel execution. The command name remains `g4bl`. Its opening message identifies the modified distribution.

## Build the command-line programs on Linux

Use a C++17 compiler or later, CMake 3.18 or later (subject to the requirements of the selected libraries), [Geant4](https://geant4.web.cern.ch/download/) with its matching datasets, [ROOT](https://root.cern/install/), GSL and single-precision FFTW3. To enable MPI, install an MPI implementation and its C++ compiler wrapper. Use the same compiler ABI for the libraries and the program.

Set `G4` and `ROOTSYS` to the two installation prefixes. Load the runtime environments of both installations. The following commands use Bash and assume that the Geant4 data are under the installation prefix.

```sh
source "$G4/bin/geant4.sh"
source "$ROOTSYS/bin/thisroot.sh"
cmake -S . -B build -DCMAKE_PREFIX_PATH="$G4;$ROOTSYS" -DG4BL_MPI=ON
cmake --build build --parallel 4
cmake --install build
export G4BL_DIR="$PWD/build"
export PATH="$G4BL_DIR/bin:$PATH"
export G4BL="$G4BL_DIR/bin/g4bl"
```

Install into the build directory as in 3.08. The install step supplies the executable, examples, tests and runtime resources. If the data are elsewhere, use `GEANT4_DATA_DIR` for the directory containing the versioned datasets or load the individual dataset variables for this Geant4 release. An existing `.data` file in `G4BL_DIR` selects a data directory. Avoid mixing datasets from different versions.

The Linux default builds the command-line tools with ROOT, GSL and FFTW. MPI is optional. Omit `-DG4BL_MPI=ON` for serial use. If necessary, select the MPI implementation with `-DMPI_CXX_COMPILER=/path/to/mpicxx`. Use `-DG4BL_ROOT=OFF`, `-DG4BL_GSL=OFF` or `-DG4BL_FFTW=OFF` to omit optional libraries and the associated functionality. For nonstandard library locations, add their prefixes to `CMAKE_PREFIX_PATH`. The upstream Qt 5 front ends, visualisation and binary packaging are outside the tested Linux configuration.

## Try an example

The cylindrical map in [checks/azimuthal](checks/azimuthal) contains a magnetic field proportional to radius. Run in a new directory since `printfield` refuses to overwrite a map.

```sh
work=$(mktemp -d)
cp checks/azimuthal/azimuthal.* "$work/"
(
    cd "$work" || exit 1
    g4bl azimuthal.g4bl
    g4bl azimuthal.g4bl map=resampled.map out=second.txt save=0
    diff -u first.txt second.txt
)
```

At `(0,10,10)` mm the result is `Bx=-0.030000` T and zero electric field. **Use a reader that understands Bphi.** In 3.08 an extra value after `Bz` can be interpreted as an electric field.

- [Field formats, sector geometry and other changes](doc/changes.md)
- [Numerical checks and comparison with 3.08](checks/README.md)
- [Build and regression results](doc/validation.md)
- [Original documentation and authorship](doc/README.txt)

## Source and licence

The initial commit [9759bbf](https://github.com/evvaletov/G4beamline/commit/9759bbff3d9b608198d528ba8b1b2e303d760dd8) imports the program, build files, examples, tests and validation inputs from `G4beamline-3.08-source.tgz` (SHA-256 `b00f0ef6f78a5f610cb6a5b868915d6d9cd171d8f602117696e3857bcfd01fb1`). The import omits the upstream PDF manuals, unused source directory and preview thumbnails. The [users guide](https://www.muonsinc.com/Website1/Muons/G4beamlineUsersGuide.pdf) is available from the authors.

G4beamline and the changes here are distributed under the [GNU General Public License, version 2 or later](COPYING), without warranty. Retain the original notices and any terms in individual files. Geant4, ROOT and the other dependencies are installed separately. The changes are maintained independently of the original authors.
