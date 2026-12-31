"""Shared pressure input selection for the two ATaCR download commands."""
from argparse import ArgumentTypeError
import re

from obspy import Stream


def pressure_code(value):
    """Accept a single pressure code or the historical ?DH wildcard."""
    value = value.upper()
    if not re.fullmatch(r"[A-Z0-9?]DH", value):
        raise ArgumentTypeError("Expected a pressure channel such as BDH or HDH")
    return value


def add_pressure_argument(parser):
    parser.add_argument(
        "--pressure-channel", type=pressure_code, default="?DH",
        help="Input pressure channel (e.g. BDH or HDH). By default, request "
             "?DH and use the highest sampling rate. The original code is "
             "saved in the SAC KUSER0 header.")


def select_pressure(stream, channel):
    """Keep all segments of the selected channel at its highest rate."""
    candidates = stream.select(channel=channel)
    if not candidates:
        return Stream()
    best = max(candidates, key=lambda tr: tr.stats.sampling_rate)
    return candidates.select(id=best.id, sampling_rate=best.stats.sampling_rate)


def download_pressure(client, sta, t1, t2, channel):
    """Request the input channel before response removal or SAC renaming."""
    print("*   -> Downloading " + channel + " data...")
    try:
        stream = client.get_waveforms(
            network=sta.network, station=sta.station, location=sta.location[0],
            channel=channel, starttime=t1, endtime=t2, attach_response=True)
    except Exception as exc:
        print("*   -> Unable to download " + channel + ": " + str(exc))
        return Stream()
    selected = select_pressure(stream, channel)
    if selected:
        print("*   -> Using " + selected[0].id)
    else:
        print("*   -> No matching pressure channel: " + channel)
    return selected
