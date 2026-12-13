#!/usr/bin/env python3
######################################################################################
# Idefix MHD astrophysical code
#
# Source file test/Radiation/pulse/testme.py
#
# Last modified : 11/2026
#
# Copyright(C) by :
# - Nicolas Scepi <nicolas.scepi@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2026)
# - Sebastien Valat <sebastien.valat@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2026)
# and other code contributors
#
# Licensed under CeCILL 2.1 License, see COPYING for more information
######################################################################################

"""

@author: glesur
"""

import os
import sys

sys.path.append(os.getenv("IDEFIX_DIR"))

import pytools.idfx_test as tst

name = "dump.0001.dmp"

tolerance = 1e-10

# The runtime physics configuration selects the geometry and the dimensions from
# the input file: these are the 1D spherical and 3D Cartesian variants.
sphInifiles = [
    ("idefix-hllc-sph-thick.ini", ["2"]),
    ("idefix-hll-sph-thick.ini", ["2"]),
    ("idefix-hllc-sph-thin.ini", ["2"]),
    ("idefix-hll-sph-thin.ini", ["2"]),
]

cartInifiles = [
    ("idefix-hllc-cart-thick.ini", ["2", "2", "1"]),
    ("idefix-hll-cart-thick.ini", ["2", "2", "1"]),
    ("idefix-hllc-cart-thin.ini", ["2", "2", "1"]),
    ("idefix-hll-cart-thin.ini", ["2", "2", "1"]),
]


def testMe(test, inifiles):
    test.configure()
    test.compile()

    # loop on all the ini files for this test
    for ini, dec in inifiles:
        test.dec = dec
        test.run(inputFile=ini)
        if test.init and not test.mpi:
            test.makeReference(filename=name)
        test.standardTest()
        test.nonRegressionTest(filename=name, tolerance=tolerance)


test = tst.idfxTest(__file__)

if not test.all:
    if test.check:
        test.checkOnly(filename=name, tolerance=tolerance)
    else:
        testMe(test, sphInifiles + cartInifiles)
else:
    for rec in [2]:
        test.vectPot = False
        test.single = False
        test.reconstruction = rec
        test.mpi = False
        testMe(test, sphInifiles + cartInifiles)

        test.mpi = True
        testMe(test, cartInifiles)
