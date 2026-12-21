import stdb
import numpy as np
from importlib.resources import files
from obspy.clients.fdsn import Client


def get_stdb():
    dbfile = str(files('obstools') / 'examples/meta/M08A.pkl')
    db = stdb.io.load_db(dbfile)
    return db['7D.M08A']

