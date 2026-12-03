"""Groundwater flow in a three-aquifer system: elastic storage in every aquitard,
K(x,y) in the aquifers, unconfined upper aquifer, wells, recharge and evaporation."""
from .tor import Tor
from .model import Model, Quduq
from .yechuvchi import Yechuvchi
from . import etalon

__all__ = ["Tor", "Model", "Quduq", "Yechuvchi", "etalon"]
__version__ = "0.1.0"
