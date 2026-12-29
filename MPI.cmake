# Modified 28 December 2026 for Eremey Valetov's independent G4beamline 3.08 distribution.
# MPI for the G4beamline program. Select an implementation with
# -DMPI_CXX_COMPILER=/path/to/mpicxx when several are installed.
find_package(MPI REQUIRED COMPONENTS CXX)
list(APPEND LIBS MPI::MPI_CXX)
