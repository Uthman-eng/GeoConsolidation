"""Fourier-series analytical reference solutions for 1D Terzaghi consolidation.

Used to verify the FEM solvers. Two variants:

- `Get_terzaghi1d_Analytical`: classical uniform initial excess pore pressure
  (closed-form Fourier coefficients).
- `Get_terzaghi1d_Analytical_u0`: arbitrary initial pore-pressure profile `u0`,
  with Fourier coefficients computed by trapezoidal quadrature over the nodes.

Note (dissertation finding): the quadrature-based benchmark is subject to
Nyquist aliasing over the discrete node array, with optimal accuracy at
N_terms = N_elements. Treat it as a reference that itself needs scrutiny.
"""

import numpy as np


def _terzaghi_uniform(H, Tx, time_step, nodes, Cv, n_terms):
    Z = np.linspace(0, H, nodes)
    Cdata = np.zeros((time_step, nodes), dtype=float)
    T = np.linspace(0, Tx, time_step, dtype=float)

    for i in np.arange(nodes):
        z = Z[i]
        for j in np.arange(len(T)):
            t = T[j]
            S = 0.0
            for n in range(n_terms):
                m = (2 * n) + 1
                S += (1.0 / m) * np.sin((m * np.pi * z) / (2.0 * H)) * np.exp(-((m**2) * (np.pi**2) * Cv * t) / (4.0 * (H**2)))

            Cn = (4.0 / np.pi) * S
            Cdata[j, i] = Cn
    return Cdata, Z, T


def Get_terzaghi1d_Analytical(H, num, P, Tx, time_step, Cv, n_terms):
    nodes = num + 1
    data, Z, T = _terzaghi_uniform(H, Tx, time_step, nodes, Cv, n_terms)
    cdata = 1 - data

    u = P * data  # to get pore pressure data

    return cdata, u, Z, T / (60 * 60 * 24)



def _terzaghi_u0(u0, H, Tx, time_step, nodes, Cv, n_terms):
    u0 = np.array(u0, dtype=float)
    Z = np.linspace(0, H, nodes)
    T = np.linspace(0, Tx, time_step, dtype=float)
    p_data = np.zeros((time_step, nodes), dtype=float)
    Bm_data = np.zeros(n_terms, dtype=float)

    for n in range(n_terms):
        m = (2 * n) + 1
        Bm_data[n] = (2.0 / H) * np.trapezoid(
            u0 * np.sin((np.pi * m * Z) / (2.0 * H)),
            Z
        )

    for j, t in enumerate(T):
        for i, z in enumerate(Z):
            S = 0.0
            for n in range(n_terms):
                m = (2 * n) + 1
                Bm = Bm_data[n]
                S += (
                    np.sin((m * np.pi * z) / (2.0 * H))
                    * np.exp(-((m**2) * (np.pi**2) * Cv * t) / (4.0 * (H**2)))
                    * Bm
                )
            p_data[j, i] = S

    return p_data, Z, T


def Get_terzaghi1d_Analytical_u0(u0, H, num, Tx, time_step, Cv, n_terms):
    nodes = num + 1
    p_data, Z, T = _terzaghi_u0(u0, H, Tx, time_step, nodes, Cv, n_terms)
    return p_data, Z, T / (60 * 60 * 24)
