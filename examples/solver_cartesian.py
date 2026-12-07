#!/usr/bin/env python3
"""
This module runs the solver using a cartesian model with:
  - Kokkos GPU or CPU memory space
  - Structured or unstructured cartesian mesh
  - Polynomial order 1, 2 or 3
  - Implementation type: CLASSIC, MAKUTU, OPTIM or SHIVA
  - Only acoustic physics is implemented for now
It demonstrates usage of pybind11 wrapped C++ classes and functions from the proxys library.
For help run with the --help option.
"""

import argparse
import os
import time
from datetime import datetime
from enum import Enum
import sys

import matplotlib.pyplot as plt
import numpy as np
import kokkos  # must be imported after matplotlib to avoid conflicts
import pyfuntides.model as Model
import pyfuntides.solver as Solver
from pyfuntides.views import copy_to_device, device_array, device_layout, device_space, to_numpy

# Create alias to use float32 and int32 types
CartesianStructBuilderFI1 = Model.CartesianStructBuilder_f32_i32_O1
CartesianStructBuilderFI2 = Model.CartesianStructBuilder_f32_i32_O2
CartesianStructBuilderFI3 = Model.CartesianStructBuilder_f32_i32_O3
CartesianUnstructBuilder = Model.CartesianUnstructBuilder_f32_i32
CartesianParams = Model.CartesianParams_f32_i32

# Avoid taking the enitre dev node for this example
os.environ.setdefault("OMP_NUM_THREADS", "6")
os.environ.setdefault("OMP_THREAD_LIMIT", "6")
os.environ.setdefault("KOKKOS_NUM_THREADS", "6")


class MemSpace(Enum):
    """
    Memory space options for Kokkos.

    Attributes
    ----------
    CPU : str
        Host memory space ("HostSpace").
    GPU : str
        Device memory of a GPU build ("CudaSpace").
    """

    CPU = "HostSpace"
    GPU = "CudaSpace"


class ModelType(Enum):
    """
    Cartesian model type options.

    Attributes
    ----------
    STRUCTURED : str
        On-the-fly generated mesh, no stored arrays.
    UNSTRUCTURED : str
        Stores mesh in arrays (coordinates, etc.)
    """

    STRUCTURED = "Structured"
    UNSTRUCTURED = "Unstructured"


class ImplemType(Enum):
    """
    Implementation type options.

    Attributes
    ----------
    CLASSIC : str
        Classic implementation.
    GEOS : str
        Geos implementation.
    OPTIM : str
        Optim implementation.
    SHIVA : str
        Shiva implementation.
    """

    CLASSIC = "Classic"
    MAKUTU = "MAKUTU"
    OPTIM = "Optim"
    SHIVA = "Shiva"


def detect_default_memspace():
    """
    Attempts to detect the default memory space expected by the C++ solver bindings
    by inspecting the docstring of the data constructor.
    Returns MemSpace.GPU.name if CUDA types are found, otherwise MemSpace.CPU.name.
    """
    try:
        # Check the docstring of the __init__ method for C++ signature
        doc = Solver.WavefieldAcoustic.__init__.__doc__
        if doc and ("CudaUVMSpace" in doc or "CudaSpace" in doc):
            return MemSpace.GPU.name
        if doc and "HostSpace" in doc:
            return MemSpace.CPU.name
    except Exception:
        pass
    return MemSpace.CPU.name


def parse_args():
    """
    Parses command line arguments.

    Returns
    -------
    argparse.Namespace
        Parsed command line arguments.
    """

    # Auto-detect default memory space based on compiled C++ bindings
    default_mem = detect_default_memspace()

    parser = argparse.ArgumentParser(
        description="Run FE Cartesian solver with Kokkos memspace selection."
    )
    parser.add_argument(
        "--mem",
        choices=[e.name for e in MemSpace],
        default=default_mem,
        help=f"Choose Kokkos memspace: {', '.join(e.name for e in MemSpace)} (default: {default_mem} [auto-detected])",
    )
    parser.add_argument(
        "--model",
        choices=[e.name for e in ModelType],
        default=ModelType.STRUCTURED.name,
        help=f"Choose model type: {', '.join(e.name for e in ModelType)} (default: {ModelType.STRUCTURED.name})",
    )
    parser.add_argument(
        "--impl",
        choices=[e.name for e in ImplemType],
        default=ImplemType.MAKUTU.name,
        help=f"Choose implementation type: {', '.join(e.name for e in ImplemType)} (default: {ImplemType.MAKUTU.name})",
    )
    parser.add_argument(
        "--order",
        type=int,
        default=2,
        choices=range(1, 4),
        help="Polynomial order of the elements (default: 2, max 3)",
    )
    parser.add_argument(
        "--domain_size",
        type=float,
        default=1500.0,
        help="Size of the cubic domain (default: 1500.0)",
    )
    parser.add_argument(
        "--ex",
        type=int,
        default=100,
        help="Number of elements in x-direction (default: 50)",
    )
    parser.add_argument(
        "--ey",
        type=int,
        default=100,
        help="Number of elements in y-direction (default: 50)",
    )
    parser.add_argument(
        "--ez",
        type=int,
        default=100,
        help="Number of elements in z-direction (default: 50)",
    )
    parser.add_argument(
        "--f0",
        type=float,
        default=5.0,
        help="Peak frequency for the Ricker source term (default: 5.0)",
    )
    parser.add_argument(
        "--dt",
        type=float,
        default=0.001,
        help="Time step size (default: 0.001)",
    )
    parser.add_argument(
        "--n_time_steps",
        type=int,
        default=1500,
        help="Number of time steps to run (default: 1500)",
    )
    parser.add_argument(
        "--n_rhs",
        type=int,
        default=2,
        help="Number of right-hand side sources (default: 2)",
    )
    parser.add_argument(
        "--on_nodes",
        action="store_true",
        default=False,
        help="Whether to apply model on nodes (default: False)",
    )
    # Sponge boundary arguments
    parser.add_argument(
        "--boundaries_size",
        type=float,
        default=0.0,
        help="Size of absorbing boundaries in meters (default: 0)",
    )
    parser.add_argument(
        "--surface_sponge",
        action="store_true",
        default=False,
        help="Enable sponge at the free surface (default: False)",
    )
    parser.add_argument(
        "--taper_delta",
        type=float,
        default=0.015,
        help="Taper delta for sponge boundaries (default: 0.015)",
    )
    return parser.parse_args()


def select_kokkos_memspace(memspace_arg):
    """
    Select the Kokkos memory space and layout.

    Parameters
    ----------
    memspace_arg : str
        The memory space argument, either 'CPU' or 'GPU'.

    Returns
    -------
    memspace : kokkos.Space
        The selected Kokkos memory space.
    layout : kokkos.Layout
        The selected Kokkos layout.
    """

    try:
        enum_value = MemSpace[memspace_arg]
    except KeyError:
        raise ValueError(f"Unknown python memory space: {memspace_arg}")
    # The bindings take views in the memory space and layout of the build (device memory on a GPU
    # build): the views are allocated there and filled by explicit copies (pyfuntides.views).
    return device_space(), device_layout()


def get_solver_model_type(model_type):
    """
    Map a ModelType value (or name) to the corresponding Solver.MeshType.

    Parameters
    ----------
    model_type : str or ModelType
        Model type name or ModelType enum value. Accepted values are
        'Structured' / ModelType.STRUCTURED and 'Unstructured' / ModelType.UNSTRUCTED.

    Returns
    -------
    Solver.MeshType
        Corresponding Solver.MeshType enum (Solver.MeshType.STRUCT or Solver.MeshType.UNSTRUCT).

    Raises
    ------
    ValueError
        If the provided model_type is unknown or unsupported.
    """

    try:
        enum_value = ModelType[model_type]
    except KeyError:
        raise ValueError(f"Unknown python model type: {model_type}")
    if enum_value == ModelType.STRUCTURED:
        return Solver.MeshType.STRUCT
    elif enum_value == ModelType.UNSTRUCTURED:
        return Solver.MeshType.UNSTRUCT
    else:
        raise ValueError(f"Unknown solver model type for: {enum_value.name}")


def get_solver_implem_type(implem_type):
    """
    Map an implementation identifier (name or enum) to the corresponding Solver.ImplemType.

    Parameters
    ----------
    implem_type : str or ImplemType
        Implementation name or ImplemType enum. Accepted names are
        'CLASSIC', 'MAKUTU', 'OPTIM', 'SHIVA' (case-insensitive when passed as enum names).

    Returns
    -------
    Solver.ImplemType
        Corresponding Solver.ImplemType enum value.

    Raises
    ------
    ValueError
        If the provided implem_type is unknown or unsupported.
    """

    try:
        enum_value = ImplemType[implem_type]
    except KeyError:
        raise ValueError(f"Unknown python implementation type: {implem_type}")
    if enum_value == ImplemType.CLASSIC:
        return Solver.ImplemType.CLASSIC
    elif enum_value == ImplemType.MAKUTU:
        return Solver.ImplemType.MAKUTU
    elif enum_value == ImplemType.OPTIM:
        return Solver.ImplemType.OPTIM
    elif enum_value == ImplemType.SHIVA:
        return Solver.ImplemType.SHIVA
    else:
        raise ValueError(
            f"Unknown solver implementation type for: {enum_value.name}"
        )


def create_model(model_type, e, h, l, order, on_nodes):
    """
    Create a Cartesian model based on the specified type.

    Parameters
    ----------
    model_type : str
        The type of model to create, either 'Structured' or 'Unstructured'.
    e : int or tuple of int
        Number of elements in each dimension (ex, ey, ez).
    h : int or tuple of float
        Element sizes in each dimension (hx, hy, hz). Required for structured models.
    l : tuple of float
        Domain sizes in each dimension (lx, ly, lz). Required for unstructured models.
    order : int
        The polynomial order of the elements.
    on_nodes : bool
        Whether to apply the model on nodes (True) or elements (False).

    Returns
    -------
    model : Model.ModelStruct or Model.ModelUnstruct
        The created Cartesian model.

    Raises
    ------
    ValueError
        If the model type is unknown.
    """

    try:
        enum_value = ModelType[model_type]
    except KeyError:
        raise ValueError(f"Unknown python model type: {model_type}")
    if enum_value == ModelType.STRUCTURED:
        return create_structured_model(e, l, order, on_nodes)
    elif enum_value == ModelType.UNSTRUCTURED:
        return create_unstructured_model(e, l, order, on_nodes)
    else:
        raise ValueError(f"Unknown model type: {enum_value.name}")


def create_structured_model(e, l, order, on_nodes):
    """
    Create a structured Cartesian model based on the specified order.

    Parameters
    ----------
    e : int
        Number of elements in each dimension (ex, ey, ez).
    l : tuple of float
        Domain sizes in each dimension (lx, ly, lz).
    order : int
        The polynomial order of the elements.
    on_nodes: bool
        Whether to apply the model on nodes (True) or elements (False).

    Returns
    -------
    model : Model.ModelStruct
        The created structured Cartesian model.

    Raises
    ------
    ValueError
        If the order is not 1, 2, or 3.
    """

    if order == 1:
        builder = CartesianStructBuilderFI1(
            e[0], l[0], e[1], l[1], e[2], l[2], on_nodes, False
        )
    elif order == 2:
        builder = CartesianStructBuilderFI2(
            e[0], l[0], e[1], l[1], e[2], l[2], on_nodes, False
        )
    elif order == 3:
        builder = CartesianStructBuilderFI3(
            e[0], l[0], e[1], l[1], e[2], l[2], on_nodes, False
        )
    else:
        raise ValueError(
            f"Order {order} is not wrapped by pybind11 (only 1, 2, 3 supported)"
        )
    return builder.get_model()


def create_unstructured_model(e, l, order, on_nodes):
    """
    Create an unstructured Cartesian model.

    Parameters
    ----------
    e : tuple of int
        Number of elements in each dimension (ex, ey, ez).
    l : tuple of float
        Domain sizes in each dimension (lx, ly, lz).
    order : int
        The polynomial order of the elements.
    on_nodes: bool
        Whether to apply the model on nodes (True) or elements (False).

    Returns
    -------
    model : Model.ModelUnstruct
        The created unstructured Cartesian model.

    Raises
    ------
    ValueError
        If the order is not 1, 2, or 3.
    """

    if order not in (1, 2, 3):
        raise ValueError(
            f"Order {order} is not wrapped by pybind11 (only 1, 2, 3 supported)"
        )
    params = CartesianParams()
    params.ex, params.ey, params.ez = e
    params.lx, params.ly, params.lz = l
    params.order = order
    params.is_model_on_nodes = on_nodes
    params.is_elastic = False
    builder = CartesianUnstructBuilder(params)
    return builder.get_model()


def create_solver(implem_type, model_type, order, on_nodes):
    """
    Create a solver based on the specified implementation type.

    Parameters
    ----------
    implem_type : str
        The implementation type, one of 'CLASSIC', 'GEOS', 'OPTIM', or 'SHIVA'.
    model_type : str
        The model type, either 'Structured' or 'Unstructured'.
    order : int
        The polynomial order of the elements.
    on_nodes : bool
        Whether the model is applied on nodes (True) or elements (False).

    Returns
    -------
    solver : Solver.Solver
        The created solver.

    Raises
    ------
    ValueError
        If the implementation type is unknown.
    """

    impl = get_solver_implem_type(implem_type)
    model = get_solver_model_type(model_type)
    model_location = (
        Solver.ModelLocationType.ONNODES
        if on_nodes
        else Solver.ModelLocationType.ONELEMENTS
    )
    # We are running an acoustic simulation in this example
    physic_type = Solver.PhysicType.ACOUSTIC

    return Solver.create_solver(
        Solver.MethodType.SEM, impl, model, model_location, Solver.PhysicType.ACOUSTIC, order
    )


def source_term(time_n, f0):
    """
    Computes the source term value at a given time for a Ricker wavelet.

    Parameters
    ----------
    time_n : float
        The current time at which to evaluate the source term.
    f0 : float
        The peak frequency of the Ricker wavelet.

    Returns
    -------
    float
        The value of the source term at the specified time.

    Notes
    -----
    The function returns zero outside the interval [-0.9 * t_peak, 2.9 * t_peak], where t_peak = 1.0 / f0.
    """

    o_tpeak = 1.0 / f0
    pulse = 0.0
    if time_n <= -0.9 * o_tpeak or time_n >= 2.9 * o_tpeak:
        return pulse

    pi = 3.14157
    lam = (f0 * pi) * (f0 * pi)
    pulse = (
        2.0
        * lam
        * (2.0 * lam * (time_n - o_tpeak) * (time_n - o_tpeak) - 1.0)
        * np.exp(-lam * (time_n - o_tpeak) * (time_n - o_tpeak))
    )
    return pulse


def get_snapshot(nx, ny, nz, pnGlobal, normalize=False):
    """
    Extracts a 2D snapshot from a 3D global array at a specified index, with optional normalization.

    Parameters
    ----------
    nx : int
        Number of grid points in the x-direction.
    ny : int
        Number of grid points in the y-direction.
    nz : int
        Number of grid points in the z-direction.
    pnGlobal : np.ndarray
        The pressure field array.
    normalize : bool
        If True, normalize the resulting 2D grid by its maximum absolute value (default: False).

    Returns
    -------
    grid : np.ndarray
        A 2D array of shape (nx, nz) representing the extracted snapshot.
    """

    offset = nx * nz * (int(ny / 2) - 1)
    grid = np.zeros((nx, nz))
    for I in range(offset, offset + nx * nz):
        i = (I - offset) % nx
        j = int((I - offset - i) / nx)
        grid[i, j] = pnGlobal[I]

    if normalize:
        maxvalue = np.abs(grid).max()
        if maxvalue != 0:
            grid = grid / maxvalue

    return grid


def setup_plot(nx, nz, cmpvalue=0.15):
    """
    Set up a matplotlib plot for a 2D slice of a Float32 array.

    Parameters
    ----------
    nx : int
        Number of grid points in the x-direction.
    nz : int
        Number of grid points in the z-direction.
    cmpvalue : float, optional
        Color map value range (default: 0.15).

    Returns
    -------
    fig : matplotlib.figure.Figure
        The created figure.
    ax : matplotlib.axes.Axes
        The created axes.
    im : matplotlib.image.AxesImage
        The image object for updating the plot.
    """

    grid = np.zeros((nx, nz))
    fig, ax = plt.subplots()
    im = ax.imshow(grid, cmap="viridis", interpolation="nearest")
    plt.colorbar(im, ax=ax, label="Intensity")
    plt.title("2D Slice of a Float32 Array")
    plt.xlabel("X-axis")
    plt.ylabel("Z-axis")
    plt.ioff()  # Prevent showing the plot interactively
    return fig, ax, im


def plot_snapshot(nx, ny, nz, pnGlobal, im, t):
    """
    Plot and save a snapshot of the simulation at the given time step.

    Parameters
    ----------
    nx, ny, nz : int
        Grid dimensions.
    pnGlobal : np.ndarray
        Pressure field array.
    im : matplotlib.image.AxesImage
        The image object for updating the plot.
    t : int
        Current time step.
    """

    grid = get_snapshot(nx, ny, nz, pnGlobal, False)
    im.set_array(grid)  # Update plot with new values
    plt.draw()  # Redraw the figure with updated data
    plt.ioff()
    plt.savefig(f"snap0{t:0{5}d}.png")


def allocate_pressure(n_dof, memspace, layout):
    """
    Allocate and initialize to 0 the pressure arrays.

    Parameters
    ----------
    n_dof : int
        Number of degrees of freedom.
    memspace : kokkos.Space
        The selected Kokkos memory space.
    layout : kokkos.Layout
        The selected Kokkos layout.

    Returns
    -------
    kk_pnGlobalPrev : kokkos array
        The Kokkos array for previous timestep pressure.
    pnGlobalPrev : np.ndarray
        The numpy array view of the previous timestep pressure.
    kk_pnGlobalCurr : kokkos array
        The Kokkos array for current timestep pressure.
    pnGlobalCurr : np.ndarray
        The numpy array view of the current timestep pressure.
    """

    kk_pnGlobalPrev = device_array([n_dof], kokkos.float32)
    pnGlobalPrev = to_numpy(kk_pnGlobalPrev)
    pnGlobalPrev[:] = 0.0
    kk_pnGlobalCurr = device_array([n_dof], kokkos.float32)
    pnGlobalCurr = to_numpy(kk_pnGlobalCurr)
    pnGlobalCurr[:] = 0.0


    copy_to_device(kk_pnGlobalPrev, pnGlobalPrev)
    copy_to_device(kk_pnGlobalCurr, pnGlobalCurr)
    return kk_pnGlobalPrev, pnGlobalPrev, kk_pnGlobalCurr, pnGlobalCurr


def allocate_rhs_term(n_rhs, n_time_steps, dt, f0, memspace, layout):
    """
    Allocate and fill the RHSTerm array for the source term.

    Parameters
    ----------
    n_rhs : int
        Number of right-hand side sources.
    n_time_steps : int
        Number of time steps.
    dt : float
        Time step size.
    f0 : float
        Source frequency.
    memspace : kokkos.Space
        The selected Kokkos memory space.
    layout : kokkos.Layout
        The selected Kokkos layout.

    Returns
    -------
    kk_RHSTerm : kokkos array
        The Kokkos array for the source term.
    RHSTerm : np.ndarray
        The numpy array view of the source term.
    """

    kk_RHSTerm = device_array([n_rhs, n_time_steps], kokkos.float32)
    RHSTerm = to_numpy(kk_RHSTerm)
    for i in range(n_time_steps):
        RHSTerm[0, i] = source_term(i * dt, f0)
        RHSTerm[1, i] = source_term(i * dt, f0)
    copy_to_device(kk_RHSTerm, RHSTerm)
    return kk_RHSTerm, RHSTerm


def allocate_rhs_weight(n_rhs, model, memspace, layout):
    """
    Allocate and fill the RHSWeights array.

    Parameters
    ----------
    n_rhs : int
        Number of right-hand side sources.
    model : Model.ModelStruct or Model.ModelUnstruct
        The model object with get_number_of_points_per_element methods.
    memspace : kokkos.Space
        The selected Kokkos memory space.
    layout : kokkos.Layout
        The selected Kokkos layout.

    Returns
    -------
    kk_RHSWeights : kokkos array
        The Kokkos array for the weights.
    RHSWeights : np.ndarray
        The numpy array view of the weights.
    """

    nb_points = model.get_number_of_points_per_element()
    kk_RHSWeights = device_array([n_rhs, nb_points], kokkos.float32)
    RHSWeights = to_numpy(kk_RHSWeights)
    for i in range(n_rhs):
        for j in range(model.get_number_of_points_per_element()):
            RHSWeights[i, j] = 1 / model.get_number_of_points_per_element()
    copy_to_device(kk_RHSWeights, RHSWeights)
    return kk_RHSWeights, RHSWeights


def allocate_rhs_element(n_rhs, ex, ey, ez, memspace, layout):
    """
    Allocate and fill the RHSElement array.

    Parameters
    ----------
    n_rhs : int
        Number of right-hand side sources.
    n_points_per_elements : int
        Number of points per element.
    memspace : kokkos.Space
        The selected Kokkos memory space.
    layout : kokkos.Layout
        The selected Kokkos layout.

    Returns
    -------
    kk_RHSElement : kokkos array
        The Kokkos array for the element indices.
    RHSElement : np.ndarray
        The numpy array view of the element indices.
    """

    kk_RHSElement = device_array([n_rhs], kokkos.int32)
    RHSElement = to_numpy(kk_RHSElement)
    RHSElement[0] = ex / 2 + ey / 2 * ex + ez / 2 * ey * ex
    RHSElement[1] = ex / 3 + ey / 2 * ex + ez / 2 * ey * ex
    copy_to_device(kk_RHSElement, RHSElement)
    return kk_RHSElement, RHSElement


def create_solver_data(kk_RHSTerm, kk_pnGlobalPrev, kk_pnGlobalCurr, kk_RHSElement, kk_RHSWeights):
    """
    Create SEMsolverData instance and associated wavefield and rhs.

    Parameters
    ----------
    kk_RHSTerm : kokkos array
        The Kokkos array for the source term.
    kk_pnGlobalPrev : kokkos array
        The Kokkos array for previous timestep pressure.
    kk_pnGlobalCurr : kokkos array
        The Kokkos array for current timestep pressure.
    kk_RHSElement : kokkos array
        The Kokkos array for the element indices.
    kk_RHSWeights : kokkos array
        The Kokkos array for the weights.

    Returns
    -------
    wavefield : Solver.WavefieldAcoustic
        The Wavefield instance for acoustic propagation.
    rhs : Solver.RhsAcoustic
        The Rhs instance for acoustic propagation.
    data : Solver.SEMsolverDataAcoustic
        The SEMsolverData instance for acoustic propagation.
    """

    wavefield = Solver.WavefieldAcoustic(kk_pnGlobalPrev, kk_pnGlobalCurr)
    rhs = Solver.RhsAcoustic(kk_RHSTerm, kk_RHSElement, kk_RHSWeights)
    data = Solver.SEMsolverDataAcoustic(wavefield, rhs)
    data.print()

    return wavefield, rhs, data


def compute_step(
    time_sample,
    dt,
    solver,
    data,
    iteration_times,
    n_time_steps,
    nx,
    ny,
    nz,
    pnGlobal,
    im,
):
    """
    Perform a single time step of the simulation, update timing, plot, and swap indices.
    This now uses the split-phase approach (compute_forces + update_solution)
    which mimics the Domain Decomposition logic in C++.

    Parameters
    ----------
    time_sample : int
        Current time step.
    dt : float
        Time step size.
    solver : Solver.Solver
        The solver instance.
    data : Solver.SEMsolverDataAcoustic
        The SEMsolverData instance.
    iteration_times : list
        List to append iteration time.
    n_time_steps : int
        Total number of time steps.
    i1, i2 : int
        Indices for pressure fields.
    nx, ny, nz : int
        Grid dimensions for the plot.
    pnGlobal : kokkos array
        Pressure field view (copied to the host for the plots).
    im : matplotlib.image.AxesImage
        The image object for updating the plot.

    Returns
    -------
    i1, i2 : int
        Updated indices for pressure fields.
    """

    iter_start = time.time()

    # 1. Compute forces (RHS of the equation)
    solver.compute_forces(dt, time_sample, data)

    # 2. Synchronize boundaries (Placeholder for distributed logic)
    # In C++, the BoundarySynchronizer is called here.
    # m_syncer->synchronize(m_solver->getForceVector(c), par_topology_);

    # 3. Update solution using mass matrix and accumulated forces
    solver.update_solution_forward(dt, data)

    iter_time = time.time() - iter_start
    iteration_times.append(iter_time)

    if time_sample % 1000 == 0:
        print(f"Average iteration time: {np.mean(iteration_times):.4f} seconds")
        print()
    if time_sample % 100 == 0:
        print(f"Time {time_sample} / {n_time_steps}")
    if time_sample % 10 == 0:
        plot_snapshot(nx, ny, nz, to_numpy(pnGlobal), im, time_sample)


def main():
    # Parse command line arguments
    args = parse_args()

    # Initialize global parameters from command-line arguments
    on_nodes = args.on_nodes
    f0 = args.f0
    dt = args.dt
    n_time_steps = args.n_time_steps
    n_rhs = args.n_rhs
    order = args.order
    domain_size = args.domain_size
    lx = ly = lz = domain_size
    ex = args.ex
    ey = args.ey
    ez = args.ez
    hx = lx / ex
    hy = ly / ey
    hz = lz / ez
    nx = ex * order + 1
    ny = ey * order + 1
    nz = ez * order + 1
    n_dof = nx * ny * nz
    n_elements = ex * ey * ez
    n_points_per_elements = (order + 1) * (order + 1) * (order + 1)

    print("==========SIMULATION PARAMETERS==========")
    print(f"order                        : {order}")
    print(f"on_nodes                     : {on_nodes}")
    print(f"memspace                     : {args.mem}")
    print(f"impl                         : {args.impl}")
    print(f"model                        : {args.model}")
    print(f"number of elements           : {n_elements}")
    print(f"number of points per element : {n_points_per_elements}")
    print(f"f0                           : {f0}")
    print(f"dt                           : {dt}")
    print(f"n_time_steps                 : {n_time_steps}")
    print(f"n_rhs                        : {n_rhs}")
    print(f"boundaries size              : {args.boundaries_size}")
    print("=========================================")

    # Setup graphic display
    print("Setting up plot...")
    _, _, im = setup_plot(nx, nz)
    print("Plot set up")

    # Initialize Kokkos
    kokkos.initialize()
    print("Kokkos initialized")
    memspace, layout = select_kokkos_memspace(args.mem)

    # Add timing variables
    start_time = time.time()
    simulation_start = datetime.now()
    iteration_times = []
    print(f"Simulation started at: {simulation_start}")

    # Create model
    print("Creating model...")
    model = create_model(
        args.model, (ex, ey, ez), (hx, hy, hz), (lx, ly, lz), order, on_nodes
    )
    print("Model created")

    # Create solver
    print("Creating solver...")
    solver = create_solver(args.impl, args.model, order, on_nodes)
    print("Solver created")

    # Initialize model
    print("Initializing model...")
    # compute_fe_init with sponge parameters
    sponge_size = [args.boundaries_size, args.boundaries_size, args.boundaries_size]
    # In C++, surface_sponge is a boolean (true/false).
    # Here we invert it if the argument logic matches "sponge-surface" vs "surface_sponge"
    # Logic in C++: const double distToFrontierX = (surface_sponge_) ? ... : ...
    # Here we pass it directly.
    solver.compute_fe_init(model, sponge_size, args.surface_sponge, args.taper_delta)
    # m_syncer->synchronize(m_solver->getMassMatrix(c), par_topology_);
    print("Model initialized")

    # allocate pressure
    print("Allocating Pressure...")
    kk_pnGlobalPrev, pnGlobalPrev, kk_pnGlobalCurr, pnGlobalCurr = allocate_pressure(n_dof, memspace, layout)
    print("Pressure allocated")

    # allocate RHS arrays
    print("Allocating RHS element...")
    kk_RHSElement, RHSElement = allocate_rhs_element(
        n_rhs, ex, ey, ez, memspace, layout
    )
    print("  - RHS element number 0", RHSElement[0])
    print("  - RHS element number 1", RHSElement[1])
    print("RHS element allocated")

    print("Allocating RHS weights...")
    kk_RHSWeights, rhsWeights = allocate_rhs_weight(n_rhs, model, memspace, layout)
    print("RHS weights allocated")

    print("Allocating RHS term...")
    kk_RHSTerm, rhsTerm = allocate_rhs_term(
        n_rhs, n_time_steps, dt, f0, memspace, layout
    )
    print("RHS term allocated")

    # Create solver data instance
    print("Creating solver data...")
    wavefield, rhs, data = create_solver_data(kk_RHSTerm, kk_pnGlobalPrev, kk_pnGlobalCurr, kk_RHSElement, kk_RHSWeights)
    print("Solver data created")

    # Loop over time steps
    for time_sample in range(n_time_steps):
        compute_step(
            time_sample,
            dt,
            solver,
            data,
            iteration_times,
            n_time_steps,
            nx,
            ny,
            nz,
            kk_pnGlobalPrev,
            im,
        )

        # Swap pressure arrays for next iteration
        data.swap_wavefields()

    # Print final timing statistics
    end_time = time.time()
    simulation_end = datetime.now()
    total_time = end_time - start_time

    print("==========SIMULATION STATISTICS==========")
    print(f"{'Start time:':<25} {simulation_start}")
    print(f"{'End time:':<25} {simulation_end}")
    print(f"{'Total runtime:':<25} {total_time:.2f} seconds")
    print(f"{'Average iteration time:':<25} {np.mean(iteration_times):.4f} seconds")
    print(f"{'Min iteration time:':<25} {np.min(iteration_times):.4f} seconds")
    print(f"{'Max iteration time:':<25} {np.max(iteration_times):.4f} seconds")
    print("=========================================")

    # release kokkos arrays and vectors
    del data
    del wavefield
    del rhs
    del solver
    del model

    # release explicit views
    del kk_pnGlobalPrev
    del kk_pnGlobalCurr
    del kk_RHSTerm
    del kk_RHSElement
    del kk_RHSWeights

    # release numpy wrappers which might hold references to views
    del pnGlobalPrev
    del pnGlobalCurr
    del rhsTerm
    del RHSElement
    del rhsWeights

    kokkos.finalize()
    print("End of  computation")


if __name__ == "__main__":
    main()
