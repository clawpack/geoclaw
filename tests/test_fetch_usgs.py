#!/usr/bin/env python
"""Tests for clawpack.geoclaw.util.fetch_usgs_gauge_data (network mocked)."""

import datetime
import json
import warnings
from urllib.error import URLError

import numpy as np
import pytest

import clawpack.geoclaw.util as util
from clawpack.geoclaw.util import fetch_usgs_gauge_data

# ------------------------------------------------------------------------------
#  fetch_usgs_gauge_data
# ------------------------------------------------------------------------------
_USGS_PARAMETERS = {
    '62620': {'parameter_name': 'Elevation, ocean/est, NAVD88',
              'parameter_description': 'Estuary or ocean water surface '
                                       'elevation above NAVD 1988, feet'},
    '00065': {'parameter_name': 'Gage height',
              'parameter_description': 'Gage height, feet'},
    '63158': {'parameter_name': 'Stream level, NGVD29',
              'parameter_description': 'Stream water level elevation above '
                                       'NGVD 1929, in feet'},
}


def _usgs_feature(time, value, unit='ft', series='ts1'):
    return {'type': 'Feature',
            'properties': {'time': time, 'value': value,
                           'unit_of_measure': unit, 'time_series_id': series}}


class _MockUsgs:
    """Stand-in for util.urlopen serving the USGS OGC API collections."""

    def __init__(self, pages, site=None, metadata=True):
        self.pages = pages          # list of feature lists, one per page
        self.site = site            # monitoring-locations properties or None
        self.metadata = metadata    # False: metadata requests fail
        self.requests = []

    def __call__(self, request, timeout=None):
        self.requests.append(request)
        url = request.full_url
        if '/parameter-codes/items/' in url:
            if not self.metadata:
                raise URLError('metadata unavailable')
            code = url.split('/parameter-codes/items/')[1].split('?')[0]
            body = {'properties': _USGS_PARAMETERS[code]}
        elif '/monitoring-locations/items/' in url:
            if not self.metadata or self.site is None:
                raise URLError('no site record')
            body = {'properties': self.site}
        elif '/continuous/items' in url:
            page = int(url.split('page=')[1]) if 'page=' in url else 0
            body = {'features': self.pages[page], 'links': []}
            if page + 1 < len(self.pages):
                body['links'].append({'rel': 'next',
                                      'href': url.split('?')[0] +
                                      '?page={}'.format(page + 1)})
        else:
            raise AssertionError(url)

        class Response:
            def __enter__(self):
                return self

            def __exit__(self, *args):
                pass

            def read(self):
                return json.dumps(body).encode('utf-8')
        return Response()


@pytest.mark.python
class TestFetchUsgsGaugeData:
    begin = datetime.datetime(2018, 9, 12, 0, 0)
    end = datetime.datetime(2018, 9, 12, 0, 30)

    def _fetch(self, monkeypatch, mock, tmp_path, **kwargs):
        monkeypatch.setattr(util, 'urlopen', mock)
        kwargs.setdefault('parameter', '62620')
        return fetch_usgs_gauge_data('02092576', self.begin, self.end,
                                     cache_dir=str(tmp_path), **kwargs)

    def test_retrieve_convert_and_cache(self, monkeypatch, tmp_path):
        mock = _MockUsgs([[_usgs_feature('2018-09-12T00:00:00+00:00', '1.0'),
                           _usgs_feature('2018-09-12T00:15:00+00:00', '2.0'),
                           _usgs_feature('2018-09-12T00:30:00+00:00', None)]])
        with warnings.catch_warnings():
            warnings.simplefilter('error')      # NAVD88 series: no warning
            d, w = self._fetch(monkeypatch, mock, tmp_path)

        np.testing.assert_equal(d, np.array(['2018-09-12T00:00',
                                             '2018-09-12T00:15',
                                             '2018-09-12T00:30'],
                                            dtype='datetime64[m]'))
        np.testing.assert_allclose(w, [0.3048, 0.6096, np.nan])

        data_url = [r.full_url for r in mock.requests
                    if '/continuous/' in r.full_url][0]
        assert '/ogcapi/v0/' in data_url
        assert 'monitoring_location_id=USGS-02092576' in data_url
        assert 'parameter_code=62620' in data_url
        assert ('datetime=2018-09-12T00%3A00%3A00Z%2F2018-09-12T00%3A30%3A00Z'
                in data_url)
        assert all(r.get_header('X-api-key') is None for r in mock.requests)

        # second call reads the cache and makes no requests
        def no_network(request, timeout=None):
            raise AssertionError('should read from cache')
        monkeypatch.setattr(util, 'urlopen', no_network)
        d2, w2 = fetch_usgs_gauge_data('USGS-02092576', self.begin, self.end,
                                       parameter='62620',
                                       cache_dir=str(tmp_path))
        np.testing.assert_equal(d2, d)
        np.testing.assert_equal(w2, w)

    def test_api_key_and_version(self, monkeypatch, tmp_path):
        mock = _MockUsgs([[_usgs_feature('2018-09-12T00:00:00Z', '1.0')]])
        self._fetch(monkeypatch, mock, tmp_path, api_key='secret',
                    api_version='v1')
        assert all(r.get_header('X-api-key') == 'secret'
                   for r in mock.requests)
        assert all('/ogcapi/v1/' in r.full_url for r in mock.requests)
        assert all('secret' not in r.full_url for r in mock.requests)

    def test_paging_and_time_zones(self, monkeypatch, tmp_path):
        # out of order across pages, one stamp with a non-UTC offset
        mock = _MockUsgs([[_usgs_feature('2018-09-12T00:15:00+00:00', '2.0')],
                          [_usgs_feature('2018-09-11T20:00:00-04:00', '1.0'),
                           _usgs_feature('2018-09-12T00:30:00Z', '0.9', 'm')]])
        aware_begin = datetime.datetime(
            2018, 9, 11, 20, 0,
            tzinfo=datetime.timezone(datetime.timedelta(hours=-4)))
        monkeypatch.setattr(util, 'urlopen', mock)
        d, w = fetch_usgs_gauge_data('02092576', aware_begin, self.end,
                                     parameter='62620',
                                     cache_dir=str(tmp_path))
        np.testing.assert_equal(d, np.array(['2018-09-12T00:00',
                                             '2018-09-12T00:15',
                                             '2018-09-12T00:30'],
                                            dtype='datetime64[m]'))
        np.testing.assert_allclose(w, [0.3048, 0.6096, 0.9])
        data_urls = [r.full_url for r in mock.requests
                     if '/continuous/' in r.full_url]
        assert len(data_urls) == 2
        assert 'datetime=2018-09-12T00%3A00%3A00Z' in data_urls[0]

    def test_gage_height_warns_with_gage_datum(self, monkeypatch, tmp_path):
        mock = _MockUsgs([[_usgs_feature('2018-09-12T00:00:00Z', '2.38')]],
                         site={'altitude': -1.0, 'vertical_datum': 'NAVD88'})
        with pytest.warns(UserWarning,
                          match=r'gage height.*not NAVD88.*-1\.0 ft NAVD88 \(normally its gage datum\)'):
            d, w = self._fetch(monkeypatch, mock, tmp_path, parameter='00065')
        # unadjusted
        np.testing.assert_allclose(w, [2.38 * 0.3048])

        # the warning is repeated when the cached data is reused
        with pytest.warns(UserWarning, match='gage height'):
            fetch_usgs_gauge_data('02092576', self.begin, self.end,
                                  parameter='00065', cache_dir=str(tmp_path))

    def test_gage_height_without_site_record(self, monkeypatch, tmp_path):
        mock = _MockUsgs([[_usgs_feature('2018-09-12T00:00:00Z', '2.38')]])
        with pytest.warns(UserWarning, match='does not give the altitude of the gage'):
            self._fetch(monkeypatch, mock, tmp_path, parameter='00065')

    def test_other_datum_warns(self, monkeypatch, tmp_path):
        mock = _MockUsgs([[_usgs_feature('2018-09-12T00:00:00Z', '1.0')]])
        with pytest.warns(UserWarning, match='relative to NGVD29, not NAVD88'):
            self._fetch(monkeypatch, mock, tmp_path, parameter='63158')

        # asking for the series' own datum is quiet
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            fetch_usgs_gauge_data('02092576', self.begin, self.end,
                                  parameter='63158', datum='NGVD29',
                                  cache_dir=str(tmp_path))

    def test_unknown_datum_warns(self, monkeypatch, tmp_path):
        mock = _MockUsgs([[_usgs_feature('2018-09-12T00:00:00Z', '1.0')]],
                         metadata=False)
        with pytest.warns(UserWarning, match='Could not determine'):
            d, w = self._fetch(monkeypatch, mock, tmp_path)
        np.testing.assert_allclose(w, [0.3048])

    def test_multiple_series_keeps_longest(self, monkeypatch, tmp_path):
        mock = _MockUsgs([[_usgs_feature('2018-09-12T00:00:00Z', '1.0', series='a'),
                           _usgs_feature('2018-09-12T00:00:00Z', '5.0', series='b'),
                           _usgs_feature('2018-09-12T00:15:00Z', '5.0', series='b')]])
        with pytest.warns(UserWarning, match='2 time series.*using the longest'):
            d, w = self._fetch(monkeypatch, mock, tmp_path)
        np.testing.assert_allclose(w, [5.0 * 0.3048, 5.0 * 0.3048])

    def test_failures_return_none(self, monkeypatch, tmp_path):
        def unreachable(request, timeout=None):
            assert timeout == 5
            raise URLError('Network is unreachable')
        monkeypatch.setattr(util, 'urlopen', unreachable)
        assert fetch_usgs_gauge_data('02092576', self.begin, self.end,
                                     cache_dir=str(tmp_path / 'a'),
                                     timeout=5) == (None, None)

        # an empty result is a failure too, and is not cached
        mock = _MockUsgs([[]])
        assert self._fetch(monkeypatch, mock, tmp_path / 'b') == (None, None)
        assert not (tmp_path / 'b' / 'usgs').exists()

        # an unexpected unit
        mock = _MockUsgs([[_usgs_feature('2018-09-12T00:00:00Z', '1.0', 'cfs')]])
        assert self._fetch(monkeypatch, mock, tmp_path / 'c') == (None, None)
