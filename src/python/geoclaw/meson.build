package = 'clawpack.geoclaw'
pkg_dir = join_paths(package.split('.'))

python_sources = {
  '': [
    '__init__.py',
    'center_gauges.py',
    'center_points.py',
    'coordinate_tools.py',
    'data.py',
    'dtopotools.py',
    'etopotools.py',
    'fgmax_tools.py',
    'fgout_tools.py',
    'gauge_tools.py',
    'geoplot.py',
    'gridded_input.py',
    'kmltools.py',
    'marching_front.py',
    'most2geoclaw.py',
    'netcdf_utils.py',
    'nonuniform_grid_tools.py',
    'okada.py',
    'plotfg.py',
    'resolution.py',
    'test.py',
    'topotools.py',
    'units.py',
    'util.py',
    'xarray_backends.py',
  ],
  'datatools': [
    '__init__.py',
    'fixdata.py',
    'iotools.py',
  ],
  'multilayer': [
    '__init__.py',
    'plot.py',
  ],
  'met': [
    '__init__.py',
    'data_storms.py',
    'gridded.py',
    'parametric.py',
    'plot.py',
    'quality.py',
    'reconstruction.py',
    'storm.py',
    'tools.py',
    'track.py',
  ],
  'surge': [
    # Deprecated alias for the 'met' package (thin re-export shims).
    '__init__.py',
    'data_storms.py',
    'gridded.py',
    'parametric.py',
    'plot.py',
    'quality.py',
    'reconstruction.py',
    'storm.py',
    'tools.py',
    'track.py',
  ],
}

foreach subpkg, subsrcs: python_sources
  sources = []
  foreach src: subsrcs
    sources += subpkg / src
  endforeach
  py.install_sources(
    sources,
    subdir: pkg_dir / subpkg,
  )
endforeach
