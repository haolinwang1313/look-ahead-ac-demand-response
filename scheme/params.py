"""Cooling characteristics of the heat pumps."""
import numpy as np


def electric_per_cooling(cop, to):
    """GridLAB-D's outdoor-temperature correction: electric kW per kW of total cooling."""
    return (-.01363961 + .01066989 * np.minimum(np.maximum(to, 40), 200)) / cop


def sensible_fraction(rh):
    """Share of the total cooling that lowers the air temperature (house_e.cpp, outdoor humidity as a fraction)."""
    return 1 / (1 + .1 + .3 / (1 + np.exp(4 - 10 * rh)))


def capacity(cap, to):
    """Total cooling capacity [kW thermal] at outdoor temperature to [degF]."""
    return cap * (1.48924533 - .00514995 * to)
