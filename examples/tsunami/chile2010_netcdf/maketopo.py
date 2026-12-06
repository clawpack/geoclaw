"""
Create topo and dtopo netCDF files needed for this example:
    etopo2min120W60W60S0S.nc         download from NOAA THREDDS server
    dtopo_usgs100227.nc              create using Okada model 

Makes .nc versions (netCDF), only works in versions >= 5.15.0

Note that 2 arcmin data is created from 30 arcsec etopo 2022 data by
coarsening in this file, assuming the download direct from the NOAA TREDDS
server works.  Since that server is sometimes unreliable, if that fails a
backup is used, downloading a copy previously created from the geoclaw server.

In setrun.py, additional coarsening by a factor of 5 is specified, so that
the resolution used in the run agrees with that of the original ../chile2010
example.
"""

import os
import numpy
from pathlib import Path

try:
    CLAW = Path(os.environ['CLAW'])
except:
    raise Exception("*** Must first set CLAW enviornment variable")

from clawpack.geoclaw import topotools, dtopotools
from clawpack.clawutil.data import get_remote_file


# Scratch directory for storing topo and dtopo files:
scratch_dir = CLAW / 'geoclaw' / 'scratch'

force = False  # set to True to regenerate even if topo_path already exists
makeplots = False # set to True to read files in and make png files

print(f'Will write files to scratch_dir = {scratch_dir}')
print(f'force = {force}')
print(f'makeplots = {makeplots}')


# NOAA THREDDS server URL for 30 arcsec global DEM:
etopo_url = topotools.remote_topo_urls['etopo22_30sec']

# create netCDF file at 2 arcminute resolution over limited area:
topo_fname = Path('etopo2min120W60W60S0S.nc')
topo_path = scratch_dir / topo_fname

topofile = topotools.TopoFile()
topofile.path = etopo_url
topofile.topo_type = 4 # netcdf
topofile.crop_extent = [-120, -60, -60, 0]
topofile.coarsen = 4 # for 2 arcmin resolution (will coarsen more in setrun)
topofile.buffer = 1  # add a row of buffer cells to make sure it covers domain

if (not topo_path.exists()) or force:
    try:
        print(f'Trying to read etopo from {topofile.path}...')
        etopo = topofile.read()
        print(f'Success!')
        print(f'etopo cellsize is {etopo.delta[0]*60:.1f} arcminutes')
        etopo.write(topo_path, topo_type=4) 
        print(f'Created {topo_path}')
    except (OSError, RuntimeError) as err:
        print(f'\n*** Failed to read from NOAA ({err}),\n'
            '    Fetch backup copy from GeoClaw...')
        # backup copy from GeoClaw website if direct download fails
        # (needed because NOAA servers are unreliable)
        url = 'http://depts.washington.edu/clawpack/geoclaw/topo/etopo/' \
                + str(topo_fname)
        get_remote_file(url, output_dir=scratch_dir, file_name=topo_fname,
                        force=force, verbose=True)
    except Exception as err:
        print(f"An unexpected error occurred: {err}")

else:
    print(f'*** Not regenerating existing topo file:\n   {topo_path}')


if makeplots:
    from matplotlib import pyplot as plt
    # reload at 10 arcmin resolution:
    topo = topotools.Topography(topo_path, topo_type=4, coarsen=5)
    topo.plot()
    plt.title(f'{topo_fname.stem}\ncoarsened to 10 arcmin')

    fname = scratch_dir / (topo_fname.stem + '.png')
    plt.savefig(fname)
    print(f'Created {fname}')


# ----------------------------------------------
# make netCDF version of dtopo file:

dtopo_fname = Path('dtopo_usgs100227.nc')
dtopo_path = scratch_dir / dtopo_fname

# Specify subfault parameters for this simple fault model consisting
# of a single subfault:

usgs_subfault = dtopotools.SubFault()
usgs_subfault.strike = 16.
usgs_subfault.length = 450.e3
usgs_subfault.width = 100.e3
usgs_subfault.depth = 35.e3
usgs_subfault.slip = 15.
usgs_subfault.rake = 104.
usgs_subfault.dip = 14.
usgs_subfault.longitude = -72.668
usgs_subfault.latitude = -35.826
usgs_subfault.coordinate_specification = "top center"

fault = dtopotools.Fault()
fault.subfaults = [usgs_subfault]

print("\nNext: Earthquake deformation, magnitude Mw = ",fault.Mw())

if (not dtopo_path.exists()) or force:
    print("Using Okada model to create dtopo file")

    x = numpy.linspace(-77, -67, 100)
    y = numpy.linspace(-40, -30, 100)
    times = [1.]

    fault.create_dtopography(x,y,times)
    dtopo = fault.dtopo
    dtopo.write(dtopo_path, dtopo_type=4)  # 4 ==> netCDF
    print(f'Created {dtopo_path}')
else:
    print(f'*** Not regenerating existing dtopo file:\n   {dtopo_path}')


if makeplots:
    from matplotlib import pyplot as plt
    # read in the pre-existing file:
    print("Reading in dtopo file...")
    dtopo = dtopotools.DTopography()
    dtopo.read(dtopo_path, dtopo_type=4)
    x = dtopo.x
    y = dtopo.y
    plt.figure(figsize=(12,7))
    ax1 = plt.subplot(121)
    ax2 = plt.subplot(122)
    fault.plot_subfaults(axes=ax1,slip_color=True)
    ax1.set_xlim(x.min(),x.max())
    ax1.set_ylim(y.min(),y.max())
    dtopo.plot_dZ_colors(1.,axes=ax2)
    fname = scratch_dir / (dtopo_fname.stem + '.png')
    plt.savefig(fname)
    print(f'Created {fname}')


