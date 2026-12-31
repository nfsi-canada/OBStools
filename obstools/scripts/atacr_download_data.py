#!/usr/bin/env python

# Copyright 2019 Pascal Audet & Helen Janiszewski
#
# This file is part of OBStools.
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in
# all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.


# Import modules and functions
import numpy as np
import pickle
import stdb
from stdb.io import frominv
import copy

from obspy.clients.fdsn import Client as FDSN_Client
from obspy.clients.filesystem.sds import Client as SDS_Client
from obspy import Stream, UTCDateTime, read_inventory

from obstools.atacr import utils

from pathlib import Path
from argparse import ArgumentParser
from os.path import exists as exist
import os.path as osp


def get_daylong_arguments(argv=None):

    parser = ArgumentParser(
        usage="%(prog)s [options] <indb>",
        description="Script used " +
        "to download and pre-process up to four-component " +
        "(1,2,Z,H), day-long seismograms to use in " +
        "noise corrections of vertical component of OBS data. " +
        "Data are requested from the internet using the client " +
        "services framework for a given date range. The stations " +
        "are processed one by one and the data are stored to disk.")
    parser.add_argument(
        "indb",
        help="Station Database to process from. Available formats are: " +
             "StDb (.pkl or .csv) or stationXML (.xml)",
        type=str)

    # General Settings
    parser.add_argument(
        "--keys",
        action="store",
        type=str,
        dest="stkeys",
        default="",
        help="Specify a comma-separated list of station keys " +
        "for which to perform the analysis. These must be " +
        "contained within the station database. Partial keys " +
        "will be used to match against those in the dictionary. " +
        "For instance, providing IU will match with all stations " +
        "in the IU network. " +
        "[Default processes all stations in the database]")
    parser.add_argument(
        "-O", "--overwrite",
        action="store_true",
        dest="ovr",
        default=False,
        help="Force the overwriting of pre-existing data. " +
        "[Default False]")
    parser.add_argument(
        "-Z", "--zcomp",
        dest="zcomp",
        type=str,
        default="Z",
        help="Specify the Vertical Component Channel Identifier. " +
        "[Default Z].")

    # Server Settings
    ServerGroup = parser.add_argument_group(
        title="Server Settings",
        description="Settings associated with FDSN datacenters for archived data.")
    ServerGroup.add_argument(
        "--server",
        action="store",
        type=str,
        dest="server",
        default="IRIS",
        help="Base URL of FDSN web service compatible "
        "server (e.g. “http://service.iris.edu”) or key string for recognized "
        "server (one of 'AUSPASS', 'BGR', 'EARTHSCOPE', 'EIDA', 'EMSC', 'ETH', "
        "'GEOFON', 'GEONET', 'GFZ', 'ICGC', 'IESDMC', 'INGV', 'IPGP', 'IRIS', "
        "'IRISPH5', 'ISC', 'KNMI', 'KOERI', 'LMU', 'NCEDC', 'NIEP', 'NOA', "
        "'NRCAN', 'ODC', 'ORFEUS', 'RASPISHAKE', 'RESIF', 'RESIFPH5', 'SCEDC', "
        "'TEXNET', 'UIB-NORSAR', 'USGS', 'USP'). [Default 'IRIS']")
    ServerGroup.add_argument(
        "--user-auth",
        action="store",
        type=str,
        dest="userauth",
        default=None,
        help="Authentification Username and Password for the " +
        "waveform server (--user-auth='username:authpassword') to access " +
        "and download restricted data. [Default no user and password]")
    ServerGroup.add_argument(
        "--eida-token",
        action="store",
        type=str,
        dest="tokenfile",
        default=None,
        help="Token for EIDA authentication mechanism, see " +
        "http://geofon.gfz-potsdam.de/waveform/archive/auth/index.php. "
        "If a token is provided, argument --user-auth will be ignored. "
        "This mechanism is only available on select EIDA nodes. The token can "
        "be provided in form of the PGP message as a string, or the filename "
        "of a local file with the PGP message in it. [Default None]")

    # Use local data directory
    DataGroup = parser.add_argument_group(
        title="Local Data Settings",
        description="Settings associated with a SeisComP database " +
        "for locally archived data.")
    DataGroup.add_argument(
        "--SDS-path",
        action="store",
        type=str,
        dest="localdata",
        default=None,
        help="Specify absolute path to a SeisComP Data Structure (SDS) " +
        "archive containing day-long SAC or MSEED files" +
        "(e.g., --SDS-path=/Home/username/Data/SDS). " +
        "See https://www.seiscomp.de/seiscomp3/doc/applications/slarchive/SDS.html " +
        "for details on the SDS format. If this option is used, it takes " +
        "precedence over the --server settings.")
    DataGroup.add_argument(
        "--dtype",
        action="store",
        type=str,
        dest="dtype",
        default='MSEED',
        help="Specify the data archive file type, either SAC " +
        " or MSEED. Note the default behaviour is to search for " +
        "SAC files. Local archive files must have extensions of " +
        "'.SAC'  or '.MSEED'. These are case dependent, so specify " +
        "the correct case here.")

    # Constants Settings
    FreqGroup = parser.add_argument_group(
        title='Frequency Settings',
        description="Miscellaneous frequency settings")
    FreqGroup.add_argument(
        "--sampling-rate",
        action="store",
        type=float,
        dest="new_sampling_rate",
        default=5.,
        help="Specify new sampling rate (float, in Hz). [Default 5.]")
    FreqGroup.add_argument(
        "--units",
        action="store",
        type=str,
        dest="units",
        default="DISP",
        help="Choose the output seismogram units. Options are: " +
        "'DISP', 'VEL', 'ACC'. [Default 'DISP']")
    FreqGroup.add_argument(
        "--pre-filt",
        action="store",
        type=str,
        dest="pre_filt",
        default=None,
        help="Specify four comma-separated corner frequencies " +
        "(float, in Hz) for deconvolution pre-filter. " +
        "[Default 0.001,0.005,45.,50.]")

    # Event Selection Criteria
    DaysGroup = parser.add_argument_group(
        title="Time Search Settings",
        description="Time settings associated with searching " +
        "for day-long seismograms")
    DaysGroup.add_argument(
        "--start",
        action="store",
        type=str,
        dest="startT",
        default="",
        help="Specify a UTCDateTime compatible string representing " +
        "the start day for the data search. This will override any " +
        "station start times. " +
        "[Default start date for each station in database]")
    DaysGroup.add_argument(
        "--end",
        action="store",
        type=str,
        dest="endT",
        default="",
        help="Specify a UTCDateTime compatible string representing " +
        "the start time for the event search. This will override any " +
        "station end times [Default end date for each station in database]")

    args = parser.parse_args(argv)

    # Check inputs
    if not exist(args.indb):
        parser.error("Input file " + args.indb + " does not exist")

    # Check Extension
    ext = args.indb.split('.')[-1]

    if ext not in ['pkl', 'xml', 'csv']:
        parser.error("Must supply a station list in .pkl, .csv or .xml format ")

    # create station key list
    if len(args.stkeys) > 0:
        args.stkeys = args.stkeys.split(',')

    # construct start time
    if len(args.startT) > 0:
        try:
            args.startT = UTCDateTime(args.startT)
        except Exception:
            parser.error(
                "Error: Cannot construct UTCDateTime from start time: " +
                args.startT)
    else:
        args.startT = None

    # construct end time
    if len(args.endT) > 0:
        try:
            args.endT = UTCDateTime(args.endT)
        except Exception:
            parser.error(
                "Error: Cannot construct UTCDateTime from end time: " +
                args.endT)
    else:
        args.endT = None

    # Parse restricted data settings
    if args.tokenfile is not None:
        args.userauth = [None, None]
    else:
        if args.userauth is not None:
            tt = args.userauth.split(':')
            if not len(tt) == 2:
                msg = ("Error: Incorrect Username and Password Strings for " +
                       "User Authentification")
                parser.error(msg)
            else:
                args.userauth = tt
        else:
            args.userauth = [None, None]

    # Check Datatype specification
    if args.dtype.upper() not in ['MSEED', 'SAC']:
        parser.error(
            "Error: Local Data Archive must be of types 'SAC'" +
            "or MSEED. These must match the file extensions for " +
            " the archived data.")

    if args.units not in ['DISP', 'VEL', 'ACC']:
        msg = ("Error: invalid --units argument. Choose among " +
               "'DISP', 'VEL', or 'ACC'")
        parser.error(msg)

    if args.pre_filt is None:
        args.pre_filt = [0.001, 0.005, 45., 50.]
    else:
        args.pre_filt = [float(val) for val in args.pre_filt.split(',')]
        args.pre_filt = sorted(args.pre_filt)
        if (len(args.pre_filt)) != 4:
            msg = ("Error: --pre-filt should contain 4 " +
                   "comma-separated floats")
            parser.error(msg)

    return args


def main(args=None):

    print()
    print("###########################################################################")
    print("#      _                     _                 _        _       _         #")
    print("#   __| | _____      ___ __ | | ___   __ _  __| |    __| | __ _| |_ __ _  #")
    print(r"#  / _` |/ _ \ \ /\ / / '_ \| |/ _ \ / _` |/ _` |   / _` |/ _` | __/ _` | #")
    print(r"# | (_| | (_) \ V  V /| | | | | (_) | (_| | (_| |  | (_| | (_| | || (_| | #")
    print(r"#  \__,_|\___/ \_/\_/ |_| |_|_|\___/ \__,_|\__,_|___\__,_|\__,_|\__\__,_| #")
    print("#                                              |_____|                    #")
    print("#                                                                         #")
    print("###########################################################################")
    print()

    if args is None:
        # Run Input Parser
        args = get_daylong_arguments()

    try:
        db, stkeys = stdb.io.load_db(fname=args.indb, keys=args.stkeys)

    # stdb=0.1.3
    except Exception:
        db = stdb.io.load_db(fname=args.indb)

        # Construct station key loop
        allkeys = db.keys()
        sorted(allkeys)

        # Extract key subset
        if len(args.stkeys) > 0:
            stkeys = []
            for skey in args.stkeys:
                stkeys.extend([s for s in allkeys if skey in s])
        else:
            stkeys = db.keys()
            sorted(stkeys)

    # Loop over station keys
    for stkey in list(stkeys):

        # Extract station information from dictionary
        sta = db[stkey]

        # Define path to see if it exists
        datapath = Path('DATA') / Path(stkey)
        if not datapath.is_dir():
            print("\nPath to "+str(datapath) +
                  " doesn't exist - creating it")
            datapath.mkdir(parents=True)

        # Establish client
        inv = None
        if args.localdata is None:
            client = FDSN_Client(
                base_url=args.server,
                user=args.userauth[0],
                password=args.userauth[1],
                eida_token=args.tokenfile)
        # Use local client for SDS
        else:
            client = SDS_Client(
                args.localdata,
                format=args.dtype)
            # Try loading the station XML to remove response
            xmlfile, ext = osp.splitext(args.indb)
            try:
                inv = read_inventory(xmlfile+".xml")
            except Exception:
                print("\nStation XML file " + xmlfile +
                      ".xml not found -> Cannot remove response")

        # Get catalogue search start time
        if args.startT is None:
            tstart = sta.startdate
        else:
            tstart = args.startT

        tstart = UTCDateTime(tstart.year, tstart.month, tstart.day)

        # Get catalogue search end time
        if args.endT is None:
            tend = sta.enddate
        else:
            tend = args.endT

        if tstart > sta.enddate or tend < sta.startdate:
            continue

        # Temporary print locations
        tlocs = copy.copy(sta.location)
        if len(tlocs) == 0:
            tlocs = ['']
        for il in range(0, len(tlocs)):
            if len(tlocs[il]) == 0:
                tlocs.append("--")
        if "--" in tlocs:
            sta.location = ['']

        # Update Display
        print("\n|===============================================|")
        print("|===============================================|")
        print("|                   {0:>8s}                    |".format(
            sta.station))
        print("|===============================================|")
        print("|===============================================|")
        print("|  Station: {0:>2s}.{1:5s}                            |".format(
            sta.network, sta.station))
        print("|      Channel: {0:2s}; Locations: {1:15s}  |".format(
            sta.channel, ",".join(tlocs)))
        print("|      Lon: {0:7.2f}; Lat: {1:6.2f}                |".format(
            sta.longitude, sta.latitude))
        print("|      Start time: {0:19s}          |".format(
            sta.startdate.strftime("%Y-%m-%d")))
        print("|      End time:   {0:19s}          |".format(
            sta.enddate.strftime("%Y-%m-%d")))
        print("|-----------------------------------------------|")
        print("| Searching day-long files:                     |")
        print("|   Start: {0:19s}                  |".format(
            tstart.strftime("%Y-%m-%d")))
        print("|   End:   {0:19s}                  |".format(
            tend.strftime("%Y-%m-%d")))

        # Split into 24-hour long segments
        dt = 3600.*24.

        t1 = tstart
        t2 = tstart + dt

        while t2 <= tend:

            # Time stamp
            tstamp = str(t1.year).zfill(4)+'.'+str(t1.julday).zfill(3)

            print("\n"+"*"*60)
            print("* Downloading day-long data for key {0} and day {1}.{2:03d}".format(
                stkey, t1.year, t1.julday))
            print("*")

            # Define file names (to check if files already exist)
            # Horizontal 1 channel
            file1 = datapath / (tstamp+'.'+sta.channel+'1.SAC')
            # Horizontal 2 channel
            file2 = datapath / (tstamp+'.'+sta.channel+'2.SAC')
            # Vertical channel
            fileZ = datapath / (tstamp+'.'+sta.channel+'Z.SAC')
            # Pressure channel
            fileP = datapath / (tstamp+'.'+sta.channel[0]+'DH.SAC')

            # If data files exist, continue
            exist = file1.exists()+file2.exists()+fileZ.exists()+fileP.exists()
            if exist > 0:
                if not args.ovr:
                    print("*   "+tstamp+"*.SAC")
                    print("*   -> Files already exist. Continuing")
                    t1 += dt
                    t2 += dt
                    continue

            print("*   " + tstamp + ".*.SAC\n")
            # A failed request must never reuse a previous day or station.
            st1, st2, stz, stp = Stream(), Stream(), Stream(), Stream()

            # Get waveforms from client, one channel at a time
            try:
                cha = sta.channel.upper() + '1'
                print("*   -> Downloading "+cha+" data... ")
                st1 = client.get_waveforms(
                    network=sta.network,
                    station=sta.station,
                    location=sta.location[0],
                    channel=cha,
                    starttime=t1,
                    endtime=t2,
                    attach_response=True)
                try:
                    dum = st1.select(component='1')[0]
                    print("*      ...done")
                except Exception:
                    print("*      Warning: Component " + cha + " not found. " +
                          "Continuing")
                    pass

            except Exception:
                print(" Client exception: Unable to download " + cha +
                      " component. Continuing")
                pass

            try:
                cha = sta.channel.upper() + '2'
                print("*   -> Downloading "+cha+" data... ")
                st2 = client.get_waveforms(
                    network=sta.network,
                    station=sta.station,
                    location=sta.location[0],
                    channel=cha,
                    starttime=t1,
                    endtime=t2,
                    attach_response=True)
                try:
                    dum = st2.select(component='2')[0]
                    print("*      ...done")
                except Exception:
                    print("*      Warning: Component " + cha + " not found. " +
                          "Continuing")
                    pass

            except Exception:
                print(" Client exception: Unable to download " + cha +
                      " component. Continuing")
                pass

            try:
                cha = sta.channel.upper() + args.zcomp
                print("*   -> Downloading "+cha+" data... ")
                stz = client.get_waveforms(
                    network=sta.network,
                    station=sta.station,
                    location=sta.location[0],
                    channel=cha,
                    starttime=t1,
                    endtime=t2,
                    attach_response=True)
                try:
                    dum = stz.select(component=args.zcomp)[0]
                    print("*      ...done")
                except Exception:
                    print("*      Warning: Component " + cha + " not found. " +
                          "Continuing")

            except Exception:
                print(" Client exception: Unable to download " + cha +
                      " component. Try setting `--zcomp`. Continuing.")
                pass

            try:
                print("*   -> Downloading ?DH data...")
                stp = client.get_waveforms(
                    network=sta.network,
                    station=sta.station,
                    location=sta.location[0],
                    channel='?DH',
                    starttime=t1,
                    endtime=t2,
                    attach_response=True)
                if len(stp) > 1:
                    print("WARNING: There are more than one ?DH trace")
                    print("*   -> Keeping the highest sampling rate")
                    print("*   -> Renaming channel to "+sta.channel[0]+"DH")
                    if stp[0].stats.sampling_rate > \
                            stp[1].stats.sampling_rate:
                        stp = Stream(traces=stp[0])
                    else:
                        stp = Stream(traces=stp[1])
                try:
                    dum = stp.select(component='H')[0]
                    print("*      ...done")
                except Exception:
                    print("*      Warning: Component ?DH not found. " +
                          "Continuing")

            except Exception:
                print(" Client exception: Unable to download ?DH component. " +
                      "Continuing")
                pass

            print("*   -> Merging streams")
            st = (st1.merge(fill_value='latest') +
                  st2.merge(fill_value='latest') +
                  stz.merge(fill_value='latest') +
                  stp.merge(fill_value='latest'))
            # ATaCR needs the vertical plus pressure or both horizontals.
            if not stz.select(component=args.zcomp) or not (
                    stp.select(component='H') or
                    (st1.select(component='1') and st2.select(component='2'))):
                print("*   -> Insufficient components for this day. Skipping")
                t1 += dt
                t2 += dt
                continue

            print("*   -> Resampling")
            # Detrend, filter
            st.detrend('demean')
            st.detrend('linear')
            st.filter(
                'lowpass',
                freq=0.5*args.new_sampling_rate,
                corners=2,
                zerophase=True)
            st.resample(args.new_sampling_rate)

            # Check streams
            print("*   -> Performing QC")
            is_ok, st = utils.QC_streams(t1, t2, st)
            if not is_ok:
                t1 += dt
                t2 += dt
                continue

            # Extracting seismic data components
            sth = (st.select(component='1') +
                   st.select(component='2') +
                   st.select(component=args.zcomp))

            # Remove responses
            print("*   -> Removing responses - Seismic data")
            try:
                sth.remove_response(
                    inventory=inv,
                    pre_filt=args.pre_filt,
                    output=args.units)
            except Exception:
                print("*   -> Inventory not found: Cannot remove instrument "+
                      "response")

            # Extract traces - Z
            print("*   -> Updating seismic metadata and writing files")
            trZ = sth.select(component=args.zcomp)[0]
            trZ = utils.update_stats(
                trZ,
                sta.latitude,
                sta.longitude,
                sta.elevation,
                sta.channel+'Z')
            trZ.write(str(fileZ), format='SAC')

            # Extract traces - H
            try:
                tr1 = sth.select(component='1')[0]
                tr2 = sth.select(component='2')[0]
                tr1 = utils.update_stats(
                    tr1,
                    sta.latitude,
                    sta.longitude,
                    sta.elevation,
                    sta.channel+'1')
                tr2 = utils.update_stats(
                    tr2,
                    sta.latitude,
                    sta.longitude,
                    sta.elevation,
                    sta.channel+'2')
                tr1.write(str(file1), format='SAC')
                tr2.write(str(file2), format='SAC')
            except Exception:
                pass

            # Extract traces - P
            try:

                trP = st.select(component='H')[0]

                print("*   -> Removing responses - Pressure data")
                try:
                    trP.remove_response(
                        inventory=inv,
                        pre_filt=args.pre_filt,
                        output='DEF')
                except Exception:
                    print("*   -> Inventory not found: Cannot " +
                          "remove instrument response")

                print("*   -> Updating pressure metadata and writing file")
                trP = utils.update_stats(
                    trP,
                    sta.latitude,
                    sta.longitude,
                    sta.elevation,
                    sta.channel[0]+'DH')
                trP.write(str(fileP), format='SAC')
            except Exception:
                print("*   -> No pressure data to write. " +
                      "Continuing")
                pass

            t1 += dt
            t2 += dt


if __name__ == "__main__":

    # Run main program
    main()
