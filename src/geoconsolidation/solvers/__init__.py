"""Verified FEM solvers for Terzaghi consolidation (the numerical core).

Must never import plotting, Streamlit, I/O, or any UI code.
"""

from .terzaghi_1d import Get_terzaghi1dMultilayer_FEA
from .terzaghi_2d import Get_terzaghi2D_FEA

__all__ = [
    "Get_terzaghi1dMultilayer_FEA",
    "Get_terzaghi2D_FEA",
]
