import kokkos
import numpy as np

from pyfuntides.views import device_array


def allocate_field(size):
    """
    Allocate a zero float32 1D view in the memory space of the bindings.

    Returns the view and a zero host array of the same size (a copy: changes to the view are read
    back with pyfuntides.views.to_numpy).
    """
    return device_array([size], kokkos.float32), np.zeros(size, dtype=np.float32)
