"""Allocation helpers for the solver binding tests.

The views are allocated in the memory space of the bindings (device memory on a GPU build) and
filled from the host by explicit copies (pyfuntides.views). Each helper returns the view and the
host array it was filled from: the host array is a copy, later changes to the view are read back
with pyfuntides.views.to_numpy.
"""

import kokkos
import numpy as np

from pyfuntides.views import copy_to_device, device_array


def _zero_pair(n_dof):
    kk_prev = device_array([n_dof], kokkos.float32)
    kk_curr = device_array([n_dof], kokkos.float32)
    return kk_prev, np.zeros(n_dof, dtype=np.float32), kk_curr, np.zeros(n_dof, dtype=np.float32)


def allocate_pressure(n_dof):
    return _zero_pair(n_dof)


def allocate_displacementx(n_dof):
    return _zero_pair(n_dof)


def allocate_displacementy(n_dof):
    return _zero_pair(n_dof)


def allocate_displacementz(n_dof):
    return _zero_pair(n_dof)


def allocate_rhs_term(n_rhs, n_time_steps, dt, f0):
    RHSTerm = np.empty((n_rhs, n_time_steps), dtype=np.float32)
    for i in range(n_time_steps):
        RHSTerm[:, i] = source_term(i * dt, f0)
    kk_RHSTerm = device_array([n_rhs, n_time_steps], kokkos.float32)
    copy_to_device(kk_RHSTerm, RHSTerm)
    return kk_RHSTerm, RHSTerm


def allocate_rhs_weight(n_rhs, model):
    nb_points = model.get_number_of_points_per_element()
    RHSWeights = np.full((n_rhs, nb_points), 1.0 / nb_points, dtype=np.float32)
    kk_RHSWeights = device_array([n_rhs, nb_points], kokkos.float32)
    copy_to_device(kk_RHSWeights, RHSWeights)
    return kk_RHSWeights, RHSWeights


def allocate_rhs_element(n_rhs, ex, ey, ez):
    RHSElement = np.zeros(n_rhs, dtype=np.int32)
    RHSElement[0] = ex / 2 + ey / 2 * ex + ez / 2 * ey * ex  # one half of slice
    if n_rhs > 1:
        RHSElement[1] = ex / 3 + ey / 2 * ex + ez / 2 * ey * ex  # one third of slice
    kk_RHSElement = device_array([n_rhs], kokkos.int32)
    copy_to_device(kk_RHSElement, RHSElement)
    return kk_RHSElement, RHSElement


def source_term(time_n, f0):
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
