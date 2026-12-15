#!/usr/bin/env python3
######################################################################################
# Idefix MHD astrophysical code
#
# Source file test/HD/forcing/testme.py
#
# Last modified : 12/2026
#
# Copyright(C) by :
# - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2021 - 2026)
# and other code contributors
#
# Licensed under CeCILL 2.1 License, see COPYING for more information
######################################################################################

"""

@author: glesur

Legacy (non-pytest) entry point for the forcing test.

For each input file, the test:

* runs the configuration to completion and compares dump.0002.dmp with its
  reference dump;
* restarts from the mid-run checkpoint dump.0001.dmp, compares the resulting
  dump.0002.dmp with the same reference again, and checks that the checkpoint
  itself was not overwritten.

References are regenerated with -init.
"""

import os
import sys

sys.path.append(os.getenv("IDEFIX_DIR"))

import pytools.idfx_test as tst

name = "dump.0002.dmp"


def testMe(test):
    test.configure()
    test.compile()
    inifiles = ["idefix.ini", "idefix-solenoidal.ini"]

    for ini in inifiles:
        # Uninterrupted run, compared with the reference.
        test.run(inputFile=ini)
        if test.init and not test.mpi:
            test.makeReference(filename=name)
        test.nonRegressionTest(filename=name, tolerance=1e-12)

        # Restart from the mid-run checkpoint and compare again.
        dump_mtime = os.path.getmtime("dump.0001.dmp")

        test.run(inputFile=ini, restart=1)
        test.nonRegressionTest(filename=name, tolerance=1e-12)

        assert dump_mtime == os.path.getmtime("dump.0001.dmp"), (
            "Dump was overwritten on restart"
        )


test = tst.idfxTest(__file__)
if not test.dec:
    test.dec = ["2", "2", "2"]

if not test.all:
    if test.check:
        test._readLog()
        test.nonRegressionTest(filename=name, tolerance=1e-12)
    else:
        testMe(test)
else:
    test.noplot = True
    test.single = False
    test.reconstruction = 2
    test.mpi = False
    testMe(test)
