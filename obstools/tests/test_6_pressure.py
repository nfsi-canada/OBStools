"""Offline pressure channel selection for both ATaCR entry points."""
from types import SimpleNamespace

import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime, read
from stdb import StDbElement
from stdb.io import write_db

from obstools.scripts import atacr_download_data as daily
from obstools.scripts import atacr_download_event as event


def trace(channel, rate, start, value):
    return Trace(np.full(16, value, dtype=float), header={
        "network": "XX", "station": "OBS", "channel": channel,
        "sampling_rate": rate, "starttime": start})


@pytest.mark.parametrize("parser", [daily.get_daylong_arguments,
                                    event.get_event_arguments])
def test_pressure_arguments(parser, tmp_path):
    db = tmp_path / "stations.pkl"
    db.touch()
    assert parser([str(db)]).pressure_channel == "?DH"
    assert parser([str(db), "--pressure-channel", "ldh"]).pressure_channel == "LDH"
    for invalid in ("BHZ", "DH", "*DH", "BDH,HDH"):
        with pytest.raises(SystemExit):
            parser([str(db), "--pressure-channel", invalid])


def test_select_preserves_all_segments():
    from obstools.scripts._pressure import select_pressure

    start = UTCDateTime("2020-01-01")
    stream = Stream([trace("BDH", 4, start, 1), trace("LDH", 1, start, 2),
                     trace("HDH", 8, start, 3), trace("HDH", 8, start + 2, 4)])
    selected = select_pressure(stream, "?DH")
    assert [tr.stats.channel for tr in selected] == ["HDH", "HDH"]
    assert len(selected.merge()[0]) == 32
    assert select_pressure(stream, "LDH")[0].stats.channel == "LDH"
    assert not select_pressure(stream, "EDH")
    assert not select_pressure(Stream(), "?DH")


@pytest.mark.parametrize("script", [daily, event])
@pytest.mark.parametrize("code,expected,value", [
    (None, "HDH", 3), ("LDH", "LDH", 2), ("BDH", "BDH", 1)])
def test_download_pressure(script, code, expected, value, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    start = UTCDateTime("2020-01-01")
    station = StDbElement(station="OBS", network="XX", channel="BH",
                          location=[""], startdate=start, enddate=start + 86400)
    write_db("stations.pkl", {"XX.OBS": station})
    requests = []

    class Client:
        def get_events(self, **kwargs):
            origin = SimpleNamespace(time=start, latitude=0, longitude=60,
                                     depth=10000)
            return [SimpleNamespace(origins=[origin],
                                    magnitudes=[SimpleNamespace(mag=6.)])]

        def get_waveforms(self, channel, **kwargs):
            if not channel.endswith("DH"):
                return Stream([trace(channel, 8, start, 0)])
            requests.append(channel)
            # Deliberately include other codes to test local selection.
            return Stream([trace("BDH", 4, start, 1), trace("LDH", 1, start, 2),
                           trace("HDH", 8, start, 3)])

    monkeypatch.setattr(script, "FDSN_Client", lambda **kwargs: Client())
    for method in ("detrend", "filter", "resample", "remove_response"):
        monkeypatch.setattr(Stream, method, lambda self, *args, **kw: self)
    monkeypatch.setattr(Trace, "remove_response", lambda self, **kw: self)
    monkeypatch.setattr(script.utils, "QC_streams", lambda t1, t2, st: (True, st))
    parser = (daily.get_daylong_arguments if script is daily
              else event.get_event_arguments)
    args = ["stations.pkl"]
    if code:
        args.extend(["--pressure-channel", code])
    script.main(parser(args))
    assert requests == [code or "?DH"]
    files = list(tmp_path.rglob("*.BDH.SAC"))
    assert len(files) == 1
    pressure = read(str(files[0]))[0]
    assert pressure.stats.channel == "BDH"
    assert pressure.stats.sac.kuser0 == expected
    np.testing.assert_array_equal(pressure.data, value)
