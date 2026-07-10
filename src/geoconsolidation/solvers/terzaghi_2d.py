from mpi4py import MPI

import numpy as np
from petsc4py import PETSc

import ufl
from dolfinx import fem, mesh
from dolfinx.fem import petsc
from dolfinx.fem.petsc import (
    assemble_vector,
    assemble_matrix,
    apply_lifting,
    set_bc)


def boussinesq_condition_2d(x, load, base):
    """Boussinesq strip-load stress at (x, depth) — the initial excess pore pressure."""
    B = base / 2
    X = x[0]
    Z = np.maximum(-x[1], 1e-12)            # depth is positive downward; avoid divide-by-zero at surface

    term1 = np.arctan((X + B) / Z) - np.arctan((X - B) / Z)
    term2 = Z * ((X + B) / ((X + B)**2 + Z**2) - (X - B) / ((X - B)**2 + Z**2))

    u = (load / np.pi) * (term1 + term2)
    u[np.isclose(x[1], 0.0)] = 0.0          # drained surface: u = 0 at y = 0
    return u

def _normalise_depth_interfaces(depths, H):
    """Turn user layer depths into full interfaces [0, ..., H], adding the ends if missing."""
    interfaces = np.asarray(depths, dtype=np.float64)

    if not np.isclose(interfaces[0], 0.0):
        interfaces = np.concatenate(([0.0], interfaces))
    if not np.isclose(interfaces[-1], H):
        interfaces = np.concatenate((interfaces, [H]))

    return interfaces


def _layer_ids_at_depths(depth_values, interfaces):
    """Which layer (0-based, top down) each depth falls in."""
    return np.digitize(depth_values, interfaces[1:], right=True)


def _build_layer_field_2d(msh, interfaces, layer_values):
    """DG0 (per-cell constant) field holding each cell's layer value, by cell-centre depth."""
    tdim = msh.topology.dim
    msh.topology.create_connectivity(tdim, 0)
    conn = msh.topology.connectivity(tdim, 0)

    num_cells_local = msh.topology.index_map(tdim).size_local
    cell_vertices = conn.array.reshape(num_cells_local, 3)

    coords = msh.geometry.x
    cell_mid_depths = -np.mean(coords[cell_vertices, 1], axis=1)
    layer_ids = _layer_ids_at_depths(cell_mid_depths, interfaces)

    DG0 = fem.functionspace(msh, ("DG", 0))
    layer_field = fem.Function(DG0)
    dofmap = DG0.dofmap

    for cell in range(num_cells_local):
        dof = dofmap.cell_dofs(cell)[0]
        layer_field.x.array[dof] = layer_values[layer_ids[cell]]

    layer_field.x.scatter_forward()
    return layer_field


def _settlement_by_surface_column(strain_hist, node_X, node_depths):
    """Trapezoid-integrate strain down each vertical column of nodes → surface settlement per x."""
    unique_X, inv = np.unique(node_X, return_inverse=True)
    settlement_surface = np.zeros((strain_hist.shape[0], unique_X.size), dtype=float)

    for x_id in range(unique_X.size):
        column_nodes = np.where(inv == x_id)[0]
        column_nodes = column_nodes[np.argsort(node_depths[column_nodes])]
        settlement_surface[:, x_id] = np.trapezoid(
            strain_hist[:, column_nodes],
            x=node_depths[column_nodes],
            axis=1,
        )

    return settlement_surface, unique_X


def Get_terzaghi2D_FEA(H: float, W: float, nx: int, load: float, final_time: float, time_steps: int, Cv, Mv, base: float, depths=None):

    dt = final_time / (time_steps - 1)
    Cv_values = np.atleast_1d(np.asarray(Cv, dtype=np.float64))
    Mv_values = np.atleast_1d(np.asarray(Mv, dtype=np.float64))

    if depths is None:
        interfaces = np.asarray([0.0, H], dtype=np.float64)
    else:
        interfaces = _normalise_depth_interfaces(depths, H)

    n_layers = len(interfaces) - 1
    if Cv_values.size != n_layers or Mv_values.size != n_layers:
        raise ValueError(
            f"Expected {n_layers} Cv and Mv values (one per layer), "
            f"got {Cv_values.size} Cv and {Mv_values.size} Mv"
        )

    msh = mesh.create_rectangle(
        MPI.COMM_WORLD,
        [np.array([-W, -H]), np.array([W, 0.0])],
        [nx, nx],
        mesh.CellType.triangle,
    )

    def initial_condition(x): # used this instead of lambda 
        return boussinesq_condition_2d(x, load, base)

    V = fem.functionspace(msh, ("Lagrange", 1))

    # Solution functions
    u_n = fem.Function(V)
    u_n.name = "u_n"
    u_n.interpolate(initial_condition)

    # Drained boundary condition: u = 0 at top surface (y = 0)
    fdim = msh.topology.dim - 1
    boundary_facets = mesh.locate_entities_boundary(
        msh, fdim,
        marker=lambda x: np.isclose(x[1], 0.0),
    )
    dofs = fem.locate_dofs_topological(V, fdim, boundary_facets)
    bc = fem.dirichletbc(PETSc.ScalarType(0), dofs, V)

    uh = fem.Function(V)
    uh.name = "uh"
    uh.interpolate(initial_condition)

    # Variational form (implicit Euler)
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    if Cv_values.size == 1:
        kappa = fem.Constant(msh, Cv_values[0])
    else:
        kappa = _build_layer_field_2d(msh, interfaces, Cv_values)

    a = (u * v) * ufl.dx + dt * kappa * ufl.dot(ufl.grad(u), ufl.grad(v)) * ufl.dx
    L = u_n * v * ufl.dx
    bilinear_form = fem.form(a)
    linear_form = fem.form(L)

    A = assemble_matrix(bilinear_form, bcs=[bc])
    A.assemble()
    b = petsc.create_vector(fem.extract_function_spaces(linear_form))

    solver = PETSc.KSP().create(msh.comm)
    solver.setOperators(A)
    solver.setType(PETSc.KSP.Type.PREONLY)
    solver.getPC().setType(PETSc.PC.Type.LU)

    u_hist = np.zeros((time_steps, uh.x.array.size), dtype=float)
    u_hist[0, :] = uh.x.array.copy()       # initial state at t = 0

    for i in range(time_steps - 1):
        with b.localForm() as loc_b:
            loc_b.set(0.0)
        assemble_vector(b, linear_form)

        apply_lifting(b, [bilinear_form], [[bc]])
        b.ghostUpdate(addv=PETSc.InsertMode.ADD_VALUES,
                      mode=PETSc.ScatterMode.REVERSE)
        set_bc(b, [bc])

        solver.solve(b, uh.x.petsc_vec)

        u_n.x.array[:] = uh.x.array
        u_n.x.scatter_forward()

        u_hist[i + 1, :] = uh.x.array.copy()

    A.destroy()
    b.destroy()
    solver.destroy()

    node_X = msh.geometry.x[:, 0].copy()
    node_Y = msh.geometry.x[:, 1].copy()
    node_depths = -node_Y

    u0 = u_hist[0, :]
    Mv_profile = Mv_values[_layer_ids_at_depths(node_depths, interfaces)]
    strain_hist = Mv_profile[None, :] * (u0[None, :] - u_hist)
    settlement_surface, unique_X = _settlement_by_surface_column(
        strain_hist,
        node_X,
        node_depths,
    )

    total_strain = Mv_profile * u0
    total_settlement_surface, _ = _settlement_by_surface_column(
        total_strain[None, :],
        node_X,
        node_depths,
    )
    total_settlement = np.max(total_settlement_surface[0, :])

    return settlement_surface, total_settlement, u_hist, unique_X, node_X, node_Y
