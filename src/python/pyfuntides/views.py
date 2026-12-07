"""Kokkos views for the FUnTiDES bindings, with explicit host <-> device copies.

The bindings take and return views in the memory space of the default Kokkos execution space
(``kokkos.DefaultMemorySpace``): device memory on a GPU build, host memory on a CPU build. The
host cannot read device memory: calling ``numpy.asarray`` on a device view crashes the process.
Every transfer therefore goes through a host mirror and ``kokkos.deep_copy``:

- ``device_array`` allocates a zero-filled view for the bindings;
- ``to_numpy`` copies a view into a new numpy array;
- ``copy_to_device`` copies a numpy array into an existing view;
- ``from_numpy`` allocates a view and fills it from a numpy array.

On a CPU build the mirror is the view itself and the copies reduce to one numpy copy.
Kokkos must be initialized before any of these functions is called.
"""

import numpy as np

import kokkos

_NUMPY_TO_KOKKOS = {
    np.dtype(np.float32): kokkos.float32,
    np.dtype(np.float64): kokkos.float64,
    np.dtype(np.int32): kokkos.int32,
    np.dtype(np.int64): kokkos.int64,
}


def device_space():
    """Memory space of the views taken by the bindings."""
    return kokkos.DefaultMemorySpace


def device_layout():
    """Layout of the views taken by the bindings: LayoutLeft on a GPU build, LayoutRight on a CPU build."""
    return kokkos.LayoutRight if kokkos.DefaultMemorySpace == kokkos.HostSpace else kokkos.LayoutLeft


def device_array(shape, dtype=kokkos.float32):
    """
    Allocate a zero-filled view in the memory space and layout of the bindings.

    Parameters
    ----------
        shape : int or sequence of int
        dtype : kokkos dtype (kokkos.float32, kokkos.int32, ...)

    Returns
    -------
        Kokkos view (zero-initialized by Kokkos)
    """
    if np.isscalar(shape):
        shape = [int(shape)]
    return kokkos.array([int(n) for n in shape], dtype=dtype, space=device_space(), layout=device_layout())


def to_numpy(view):
    """
    Copy a view into a new numpy array (device -> host).

    The array does not share memory with the view: later changes to either are not seen by the
    other.
    """
    host = kokkos.create_mirror_view(view)
    kokkos.deep_copy(host, view)
    return np.array(np.asarray(host), copy=True)


def copy_to_device(view, array):
    """
    Copy a numpy array (or a scalar) into an existing view (host -> device).

    The array is broadcast to the shape of the view and converted to its type.
    """
    host = kokkos.create_mirror_view(view)
    np.asarray(host)[...] = array
    kokkos.deep_copy(view, host)


def from_numpy(array, dtype=None):
    """
    Allocate a view of the shape of a numpy array and fill it (host -> device).

    Parameters
    ----------
        array : array-like
        dtype : kokkos dtype, default: the one matching the numpy dtype of the array
                (float32, float64, int32 or int64)
    """
    array = np.asarray(array)
    if dtype is None:
        try:
            dtype = _NUMPY_TO_KOKKOS[array.dtype]
        except KeyError:
            raise TypeError(f"from_numpy: no Kokkos type for numpy dtype {array.dtype}; pass dtype") from None
    view = device_array(array.shape if array.ndim else [1], dtype)
    copy_to_device(view, array)
    return view
