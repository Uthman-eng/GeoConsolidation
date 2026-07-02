"""Analytical (Fourier series) reference solutions used to verify the FEM solvers."""

from .terzaghi_1d import Get_terzaghi1d_Analytical, Get_terzaghi1d_Analytical_u0

__all__ = [
    "Get_terzaghi1d_Analytical",
    "Get_terzaghi1d_Analytical_u0",
]
