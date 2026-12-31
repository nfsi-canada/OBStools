"""Offline regressions for day-long requests spanning several stations."""

import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime, read
from obspy.clients.fdsn.header import FDSNNoDataException
from stdb import StDbElement
from stdb.io import write_db

from obstools.scripts import atacr_download_data as daily


START = UTCDateTime("2020-01-01")


def run_download(tmp_path, monkeypatch, missing, days=1, empty=False):
    monkeypatch.chdir(tmp_path)
    stations = {
        "XX." + code: StDbElement(
            station=code, network="XX", channel="BH", location=[""],
            startdate=START, enddate=START + days * 86400)
        for code in ("A", "B", "C")
    }
    write_db("stations.pkl", stations)

    class Client:
        def get_waveforms(self, network, station, channel, starttime, **kwargs):
            if (station, starttime.julday, channel) in missing:
                if empty:
                    return Stream()
                raise FDSNNoDataException("Missing test channel")
            return Stream([Trace(np.ones(16), header={
                "network": network, "station": station,
                "channel": channel.replace("?", "B"), "starttime": starttime,
                "sampling_rate": 10.0})])

    monkeypatch.setattr(daily, "FDSN_Client", lambda **kwargs: Client())
    # Exercise the request loop and real SAC I/O without day-long arrays.
    for method in ("detrend", "filter", "resample", "remove_response"):
        monkeypatch.setattr(Stream, method, lambda self, *args, **kw: self)
    monkeypatch.setattr(Trace, "remove_response", lambda self, **kw: self)
    monkeypatch.setattr(daily.utils, "QC_streams", lambda t1, t2, st: (True, st))
    daily.main(daily.get_daylong_arguments(["stations.pkl"]))
    output = {}
    for path in sorted((tmp_path / "DATA").glob("*/*.SAC")):
        tr = read(str(path))[0]
        assert path.parent.name == tr.stats.network + "." + tr.stats.station
        assert int(path.name.split(".")[1]) == tr.stats.starttime.julday
        output.setdefault((tr.stats.station, tr.stats.starttime.julday), set()).add(
            tr.stats.channel)
    return output


@pytest.mark.parametrize("empty", [False, True])
def test_missing_vertical_does_not_stop_later_stations(tmp_path, monkeypatch, empty):
    result = run_download(tmp_path, monkeypatch, {("B", 1, "BHZ")}, empty=empty)
    assert set(result) == {("A", 1), ("C", 1)}


def test_first_station_without_pressure(tmp_path, monkeypatch):
    result = run_download(tmp_path, monkeypatch, {("A", 1, "?DH")})
    assert result["A", 1] == {"BH1", "BH2", "BHZ"}
    assert result["C", 1] == {"BH1", "BH2", "BHZ", "BDH"}


def test_no_horizontal_pair_or_pressure_from_previous_day(tmp_path, monkeypatch):
    missing = {("A", 2, "?DH"), ("B", 1, "BH1"), ("B", 1, "BH2")}
    result = run_download(tmp_path, monkeypatch, missing, days=2)
    assert result["A", 2] == {"BH1", "BH2", "BHZ"}
    assert result["B", 1] == {"BHZ", "BDH"}
    assert len(result) == 6


def test_insufficient_components_skip_only_one_day(tmp_path, monkeypatch):
    missing = {("A", 1, ch) for ch in ("BH1", "BH2", "?DH")}
    result = run_download(tmp_path, monkeypatch, missing, days=2)
    assert ("A", 1) not in result and len(result) == 5
