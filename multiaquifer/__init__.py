"""Groundwater flow in a three-aquifer system: elastic storage in every aquitard,
K(x,y) in the aquifers, unconfined upper aquifer, wells, recharge and evaporation."""
from .mesh import Grid
from .model import Model, Well
from .fv_solver import Solver
from . import analytical

__all__ = ["Grid", "Model", "Well", "Solver", "analytical"]
__version__ = "0.1.0"
