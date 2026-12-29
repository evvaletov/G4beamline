# SPDX-License-Identifier: GPL-2.0-or-later
# Geant4Config.cmake describes the datasets of the selected installation.
# Reuse the versioned names even if the binary distribution has been moved.
if(NOT Geant4_DATASETS)
    message(FATAL_ERROR "The selected Geant4 package has no dataset definitions")
endif()
set(G4BL_DATASETS "")
set(required_data G4LEDATA G4LEVELGAMMADATA G4RADIOACTIVEDATA
                  G4PARTICLEXSDATA G4ENSDFSTATEDATA)
foreach(dataset IN LISTS Geant4_DATASETS)
    set(env "${Geant4_DATASET_${dataset}_ENVVAR}")
    get_filename_component(dir "${Geant4_DATASET_${dataset}_PATH}" NAME)
    string(REGEX REPLACE "^${dataset}" "" version "${dir}")
    if(NOT version MATCHES "^[0-9]+([.][0-9]+)*$")
        message(FATAL_ERROR "Cannot identify the version of ${dataset} in ${dir}")
    endif()
    # Three archive prefixes differ from the extracted directory names.
    set(archive "${dataset}")
    if(NOT archive MATCHES "^G4")
        set(archive "G4${archive}")
    endif()
    set(required false)
    if(env IN_LIST required_data)
        set(required true)
    endif()
    string(APPEND G4BL_DATASETS
        " {\"${env}\", \"${archive}.${version}\", \"${dir}\", 0, \"see CERN release\", ${required}},\n")
endforeach()
configure_file(Geant4Datasets.hh.in "${CMAKE_BINARY_DIR}/Geant4Datasets.hh" @ONLY)
