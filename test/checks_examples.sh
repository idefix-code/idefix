#!/bin/bash
######################################################################################
# Idefix MHD astrophysical code
#
# Source file test/checks_examples.sh
#
# Last modified : 12/2026
#
# Copyright(C) by :
# - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2021 - 2026)
# and other code contributors
#
# Licensed under CeCILL 2.1 License, see COPYING for more information
######################################################################################

# check that the provided examples (which do not have a reference case) compile and run for a few loops

# NB: only examples that can be configured and run standalone belong to this list:
# they must ship a default idefix.ini and a self-contained setup.cpp (initial
# conditions included). Examples that need a restart dump, a python driver or an
# ini file that is not committed yet are listed in the "skipped" section below
# with the reason why.

rep_example_list=""
# HD
rep_example_list="${rep_example_list} HD/KHI"
rep_example_list="${rep_example_list} HD/RWI-cavity"
rep_example_list="${rep_example_list} HD/VSI"
# MHD
rep_example_list="${rep_example_list} MHD/RotorCartesian"
rep_example_list="${rep_example_list} MHD/RotorPolar"
rep_example_list="${rep_example_list} MHD/advectionOBlique"
rep_example_list="${rep_example_list} MHD/AmbipolarShearingBox"
rep_example_list="${rep_example_list} MHD/AmbipolarWind"
rep_example_list="${rep_example_list} MHD/FieldLoop"
rep_example_list="${rep_example_list} MHD/HallDisk"
rep_example_list="${rep_example_list} MHD/disk"
rep_example_list="${rep_example_list} MHD/diskSpherical"
# Dust
rep_example_list="${rep_example_list} Dust/StreamingInstability"
rep_example_list="${rep_example_list} Dust/FargoPlanet"
# Radiation
rep_example_list="${rep_example_list} Radiation/crossing_beams"
rep_example_list="${rep_example_list} Radiation/novae_like"
rep_example_list="${rep_example_list} Radiation/radiation_drag"
rep_example_list="${rep_example_list} Radiation/sublimation_3D_MRI"
rep_example_list="${rep_example_list} Radiation/thermal_wind"

# Radiation examples deliberately left out of the smoke test (cannot run
# standalone for a few cycles):
# - Radiation/dynamic_diffusion:            no idefix.ini committed yet (work in progress)
# - Radiation/novae_like_3D:                512x800x512 grid (~2e8 cells), OOM in a smoke test
# - Radiation/novae_like_3D_no_damping:     1024x512x512 grid, too large for a smoke test (OOM)
# - Radiation/novae_like_3D_no_damping_rad: no default idefix.ini, requires a restart dump
#                                           of the pure-MHD novae_like_3D_no_damping run
# - Radiation/steady_state_sublimation:    initial conditions only provided by its
#                                           python driver (needs Idefix_PYTHON=ON)
# - Radiation/sublimation_2D_viscous:       no gas initial conditions in setup.cpp (NaNs at t=0)

# refer to the parent dir of this file, wherever this is called from
# a python equivalent is e.g.
#
# import pathlib
# TEST_DIR = pathlib.Path(__file__).parent
TEST_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" >/dev/null 2>&1 && pwd )"


function resolve_path {
    # resolve relative paths
    # work around the fact that `realpath` is not bundled with every UNIX distro
    echo "`cd "$1";pwd`"
}

target_dir=$(resolve_path $TEST_DIR/..)

if [ -n "${IDEFIX_DIR:-}" ] && [ -d "${IDEFIX_DIR:-}" ] ; then
    global_dir=$(resolve_path "$IDEFIX_DIR")
    if [ "$target_dir" != "$global_dir" ] ; then
        echo \
        "Warning: IDEFIX_DIR is set globally to $global_dir" \
        ", but is redefined to $target_dir"
    fi
fi

export IDEFIX_DIR=$target_dir
echo $IDEFIX_DIR

# extra options are forwarded to cmake (e.g. -DIdefix_MHD=ON)
options=$@

failed_list=""
nrun=0

for rep in $rep_example_list; do

    nrun=$((nrun+1))
    # use a brand new working directory for each example, so that no build
    # artefact (Makefile, CMakeCache, objects, binary...) of a previous
    # example can leak into the next one
    TMP_DIR="$(mktemp -d)" || { echo "!!!! mktemp failed, aborting"; exit 1; }

    echo "***********************************************"
    echo "Configuring  $rep"
    echo "Using $TMP_DIR as working directory"
    echo "***********************************************"

    if ! cp -R "$TEST_DIR/$rep/." "$TMP_DIR/" ; then
        echo "!!!! Example $rep failed: cannot copy sources from $TEST_DIR/$rep"
        failed_list="${failed_list} $rep(copy)"
    elif ( cd "$TMP_DIR" && cmake $IDEFIX_DIR $options ) ; then
        echo "***********************************************"
        echo "Making  $rep"
        echo "***********************************************"
        if ( cd "$TMP_DIR" && make -j 8 ) ; then
            echo "***********************************************"
            echo "Running  $rep"
            echo "***********************************************"
            if ( cd "$TMP_DIR" && ./idefix -maxcycles 10 -nowrite -Werror ) ; then
                echo "*** $rep: OK"
            else
                echo "!!!! Example $rep failed running"
                failed_list="${failed_list} $rep(run)"
            fi
        else
            echo "!!!! Example $rep failed during compilation"
            failed_list="${failed_list} $rep(make)"
        fi
    else
        echo "!!!! Example $rep failed during configuration"
        failed_list="${failed_list} $rep(cmake)"
    fi

    echo "***********************************************"
    echo "Cleaning  $rep in $TMP_DIR"
    echo "***********************************************"
    cd "$TEST_DIR"
    rm -rf "$TMP_DIR"

done

echo "***********************************************"
echo "Ran $nrun examples"
if [ -n "$failed_list" ] ; then
    # run all examples before reporting, so that a single broken example does
    # not hide the status of the others
    echo "Failed examples:$failed_list"
    echo "Test FAILED"
    exit 1
else
    echo "Test was successfull"
    exit 0
fi
