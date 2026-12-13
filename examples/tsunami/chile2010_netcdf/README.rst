
.. _geoclaw_examples_tsunami_chile2010_netcdf:

Tsunami arising offshore Maule, Chile, Feb. 27, 2010 
=====================================================

Version of the chile2010 example illustrating use of netCDF input files
and other new features from Version 5.15.0.

See ../chile2010/README.rst for more details about the test problem.

Note: To run this example you must have netCDF installed, and you may need to

    make new

if you haven't recompiled everything with the netCDF compile flags before.
(These are set in the Makefile).

To switch to running a different example that does not have these flags in
the Makefile, you may have to `make new` again.

To run this example you first have to download a netCDF topo file and create
a netCDF dtopo file using maketopo.py (via `python maketopo.py` or `make topo`).

Note the topo file used is at a resolution of 2 arcmin, and
is created from 30 arcsec etopo 2022 data by
coarsening in this file, assuming the download direct from the NOAA TREDDS
server works.  Since that server is sometimes unreliable, if that fails a
backup is used, downloading a copy previously created from the geoclaw server.

In setrun.py, additional coarsening by a factor of 5 is specified, so that
the resolution used in the run agrees with that of the original ../chile2010
example (10 arcmin).

This is done to illustrate how coarsening can be specified in setrun.py

Note that computational results do not agree exactly with those of
../chile2010, since the newer etopo 2022 data differs from the older etopo
data used in that directory.

Shifting from Longitude W to E
------------------------------

The file `setrunE.py` illustrates how to use the `x_shift` attribute of
`topotools.TopoFile` and `dtopotools.DTopoFile` to shift the coordinates of
all the input files by 360 degrees.  Note that the gauge locations and
flagregion specifications must also be shifted by 360 in order to produce
comparable solutions.

To run this version:

    make data SETRUN_FILE=setrunE.py
    make output

Version
-------

- new for v5.15.0 release, December, 2026

