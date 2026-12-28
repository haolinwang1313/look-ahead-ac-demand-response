"""Five-minute temperature and relative humidity."""
import csv
import numpy as np

DT = 1 / 12


def read_weather(path):
    r = list(csv.DictReader(open(path)))
    to, rh = (np.array([float(x[k]) for x in r]) for k in ('temperature', 'humidity'))
    return to, rh
