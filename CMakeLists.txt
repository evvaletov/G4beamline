# Modified 28 and 29 December 2026 for Eremey Valetov's G4beamline 3.08-EV distribution.
#	CMakeLists.txt for G4beamline
#
#	Options:
#		G4BL_VISUAL	enable visualization, including OGLSQt.
#				Geant4 must be built with visualization
#				and QT; G4BL_GUI must be ON.
#		G4BL_GUI	enables the GUI programs. Requires Qt 5.X,
#				which cmake must be able to find. Can be OFF
#				only on Linux (e.g. for a supercomputer).
#       G4BL_ROOT   use ROOT (ROOT_DIR or CMAKE_PREFIX_PATH)
#       G4BL_GSL    use GSL (GSL_DIR is an optional prefix)
#       G4BL_FFTW   use single-precision FFTW (FFTW_DIR is an optional prefix)
#       G4BL_MPI    find the selected MPI C++ compiler wrapper
#       G4BL_PACKAGE   run the upstream distribution scripts during install
#
# Geant4 may be supplied via Geant4_DIR, GEANT4_DIR or CMAKE_PREFIX_PATH.
# For consistency with g4bltest and the front ends install into the build tree.
#
cmake_minimum_required(VERSION 3.18)
cmake_policy(SET CMP0043 NEW)
cmake_policy(SET CMP0020 NEW)
cmake_policy(SET CMP0100 NEW)
project(G4beamline)
###
### This is the only definition of G4BLVERSION
### (Everybody else gets it from here. Some use grep+sed; don't change syntax.)
###
set(G4BLVERSION 3.08-EV)
message(STATUS "G4BLVERSION=${G4BLVERSION}")
 
# install must be the same as $PWD (the binary dir)
set(CMAKE_INSTALL_PREFIX "${CMAKE_BINARY_DIR}" CACHE PATH "Install dir" FORCE)

# only support Release builds
set(CMAKE_CONFIGURATION_TYPES "Release" CACHE STRING "Release only" FORCE)
set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Release only" FORCE)
###set(CMAKE_CONFIGURATION_TYPES "Debug" CACHE STRING "Debug only" FORCE)
###set(CMAKE_BUILD_TYPE "Debug" CACHE STRING "Debug only" FORCE)

# Configuration options
message(STATUS "")
set(default_gui ON)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    set(default_gui OFF)
endif()
option(G4BL_GUI "Build the GUI programs (g4blgui, g4bldata)." ${default_gui})
option(G4BL_VISUAL "Build with visualization (incl. OGLSQt)." ${G4BL_GUI})
message(STATUS "G4BL_VISUAL=${G4BL_VISUAL}")
message(STATUS "G4BL_GUI=${G4BL_GUI}")
set(G4BL_ROOT ON CACHE BOOL "Build with Root.")
message(STATUS "G4BL_ROOT=${G4BL_ROOT}")
set(G4BL_GSL ON CACHE BOOL "Use GSL Library.")
message(STATUS "G4BL_GSL=${G4BL_GSL}")
set(G4BL_FFTW ON CACHE BOOL "Use FFTW Library")
message(STATUS "G4BL_FFTW=${G4BL_FFTW}")
option(G4BL_PACKAGE "Bundle the legacy distribution at install time" OFF)
set(G4BL_MPI OFF CACHE BOOL "Build with MPI.")
message(STATUS "G4BL_MPI=${G4BL_MPI}")
set(GEANT4_DIR "$ENV{GEANT4_DIR}" CACHE PATH "Directory containing Geant4")
message(STATUS "GEANT4_DIR=${GEANT4_DIR}")

# check consistency of options
if(NOT G4BL_GUI)
	if(${CMAKE_SYSTEM_NAME} MATCHES "Darwin")
		message(FATAL_ERROR "Mac OS X needs G4BL_GUI=ON")
	elseif(${CMAKE_SYSTEM_NAME} MATCHES "Linux")
		message(STATUS "G4BL_GUI=OFF, so the Qt library is not used.")
	elseif(${CMAKE_SYSTEM_NAME} MATCHES "Windows")
		message(FATAL_ERROR "Windows needs G4BL_GUI=ON")
	endif()
	if(G4BL_VISUAL)
		message(FATAL_ERROR "G4BL_VISUAL needs G4BL_GUI=ON")
	endif()
endif()

if(G4BL_ROOT)
	set(ROOT_DIR "$ENV{ROOTSYS}" CACHE PATH "Directory containing Root")
	if(ROOT_DIR AND NOT IS_DIRECTORY "${ROOT_DIR}")
		message(FATAL_ERROR "ROOT_DIR=${ROOT_DIR} does not exist")
	endif()
endif()

###
### add the directory for each executable to be built
###
add_subdirectory(g4bl)
add_subdirectory(g4bltest)
add_subdirectory(g4blmpi)  # always built for "g4blmpi --check"
if(G4BL_GUI)
	add_subdirectory(g4blgui)
	add_subdirectory(g4bldata)
endif()

# Only the dataset helper needs the generated Geant4Datasets.hh.
set(data_targets g4bl g4bltest g4blmpi)
if(G4BL_GUI)
    list(APPEND data_targets g4blgui g4bldata)
endif()
set_property(SOURCE g4bl/Geant4Data.cc TARGET_DIRECTORY ${data_targets}
             APPEND PROPERTY INCLUDE_DIRECTORIES "${CMAKE_BINARY_DIR}")

###
### installation
###
install(DIRECTORY Resources bin doc examples share test validation 
	DESTINATION . USE_SOURCE_PERMISSIONS)
install(DIRECTORY checks DESTINATION . USE_SOURCE_PERMISSIONS
        PATTERN "__pycache__" EXCLUDE PATTERN "*.pyc" EXCLUDE)
install(FILES COPYING README.md doc/README.txt DESTINATION .)

add_subdirectory(finalize)
