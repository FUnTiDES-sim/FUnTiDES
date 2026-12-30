"""compute_forces_begin + compute_forces_end give the time step of compute_forces."""

import kokkos
import numpy as np
import pyfuntides.model as Model
import pyfuntides.solver as Solver
import pytest
from pyfuntides.views import copy_to_device, device_array, to_numpy

DT = 1e-3
ISO, VTI, TTI = Model.AnisotropyType.ISO, Model.AnisotropyType.VTI, Model.AnisotropyType.TTI


def view(array):
    array = np.asarray(array)
    out = device_array(list(array.shape), kokkos.int32 if array.dtype == np.int32 else kokkos.float32)
    copy_to_device(out, array)
    return out


class Case:
    """Solver with random fields and one source; step(lists) gives the fields after one time step."""

    def __init__(self, dim, order, on_nodes, elastic, mesh="unstruct", anisotropy=None, attenuation=False):
        cells = (9, 1, 7) if dim == 2 else (6, 5, 4)
        if mesh == "struct":
            builder = getattr(Model, f"CartesianStructBuilder_f32_i32_O{order}")
            model = builder(cells[0], 100.0, cells[1], 100.0, cells[2], 100.0, on_nodes, elastic).get_model()
        else:
            params = Model.CartesianParams_f32_i32(order, *cells, 900.0, 1.0 if dim == 2 else 500.0, 700.0,
                                                   on_nodes, elastic)
            model = (Model.CartesianUnstruct2DBuilder_f32_i32 if dim == 2
                     else Model.CartesianUnstructBuilder_f32_i32)(params).get_model()
        self.model = model
        self.n_elements = int(np.prod(cells))
        self.solver = Solver.create_solver(
            Solver.MethodType.SEM, Solver.ImplemType.MAKUTU,
            Solver.MeshType.STRUCT if mesh == "struct" else Solver.MeshType.UNSTRUCT,
            Solver.ModelLocationType.ONNODES if on_nodes else Solver.ModelLocationType.ONELEMENTS,
            Solver.PhysicType.ELASTIC if elastic else Solver.PhysicType.ACOUSTIC, order, dim=dim)
        if anisotropy is not None:
            self.solver.set_anisotropy_type(anisotropy)
        if attenuation:
            self.solver.set_sls_attenuation([30.0])
        self.attenuation = attenuation
        self.solver.compute_fe_init(model)
        n, points = model.get_number_of_nodes(), model.get_number_of_points_per_element()
        self.components = 3 if elastic else 1
        rng = np.random.default_rng(0)
        self.start = rng.standard_normal((2 * self.components, n)).astype(np.float32)
        self.fields = [view(f) for f in self.start]                    # previous, current of each component
        source = view(np.array([self.n_elements // 2], np.int32))
        weights = view(np.full((1, points), 1.0 / points, np.float32))
        terms = [view(np.full((1, 2), 1e3, np.float32)) for _ in range(self.components)]
        if elastic:
            self.data = Solver.SEMsolverDataElastic(Solver.WavefieldElastic(*self.fields),
                                                    Solver.RhsElastic(*terms, source, weights))
        else:
            self.data = Solver.SEMsolverDataAcoustic(Solver.WavefieldAcoustic(*self.fields),
                                                     Solver.RhsAcoustic(terms[0], source, weights))

    def step(self, lists=None):
        for f, values in zip(self.fields, self.start):
            copy_to_device(f, values)
        if self.attenuation:
            self.solver.compute_fe_init(self.model)                    # memory variables back to zero
        if lists is None:
            self.solver.compute_forces(DT, 1, self.data)
        else:
            self.solver.compute_forces_begin(DT, 1, self.data, lists[0])
            self.solver.compute_forces_end(self.data, lists[1])
        forces = np.array([to_numpy(self.solver.get_force_vector(c)) for c in range(self.components)])
        self.solver.update_solution_forward(DT, self.data)
        return forces, np.array([to_numpy(f) for f in self.fields])


def split(n, first):
    """Element lists: the elements of ``first`` and the others."""
    mask = np.zeros(n, bool)
    mask[first] = True
    return [view(np.flatnonzero(m).astype(np.int32)) for m in (mask, ~mask)]


CASES = [dict(dim=3, order=o, on_nodes=n, elastic=e, mesh=m)
         for o in (1, 2, 3) for n in (False, True) for e in (False, True) for m in ("struct", "unstruct")]
CASES += [dict(dim=3, order=2, on_nodes=True, elastic=True, anisotropy=a) for a in (VTI, TTI)]
CASES += [dict(dim=3, order=2, on_nodes=False, elastic=e, attenuation=True) for e in (False, True)]
CASES += [dict(dim=2, order=o, on_nodes=n, elastic=False) for o in (1, 3) for n in (False, True)]


@pytest.mark.parametrize("case", CASES, ids=lambda c: "-".join(f"{k}={v}" for k, v in c.items()))
def test_two_parts_give_the_whole_step(case):
    if case["dim"] == 2 and not hasattr(Model, "CartesianUnstruct2DBuilder_f32_i32"):
        pytest.skip("FUnTiDES built without COMPILE_SEM_2D")
    c = Case(**case)
    assert c.solver.has_split_forces()
    n = c.n_elements
    rng = np.random.default_rng(1)
    whole = c.step()
    assert np.abs(whole[0]).max() > 0 and np.isfinite(whole[1]).all()
    # The solver keeps tables of the last two lists: come back to the first ones after others
    a, b = split(n, rng.permutation(n)[: n // 3]), split(n, np.arange(n // 2))
    empty, everything = split(n, np.arange(0)), split(n, np.arange(n))
    for lists in (a, a, b, a, empty, everything, None, a):
        for got, expected in zip(c.step(lists), whole):
            assert np.abs(got - expected).max() <= 2e-5 * np.abs(expected).max()


def test_first_part_gives_the_final_values_of_its_nodes():
    """Nodes held by no element of the second part: final after compute_forces_begin (they can be sent)."""
    c = Case(dim=3, order=2, on_nodes=False, elastic=False)
    whole = c.step()[0][0]
    first = np.arange(c.n_elements // 2)
    lists = split(c.n_elements, first)
    n1 = range(3)
    others = {c.model.global_node_index(int(e), i, j, k)
              for e in range(first.size, c.n_elements) for i in n1 for j in n1 for k in n1}
    final = np.setdiff1d(np.arange(whole.size), list(others))
    assert 0 < final.size < whole.size
    for f, values in zip(c.fields, c.start):
        copy_to_device(f, values)
    c.solver.compute_forces_begin(DT, 1, c.data, lists[0])
    begun = to_numpy(c.solver.get_force_vector(0))
    assert np.abs(begun[final] - whole[final]).max() <= 2e-5 * np.abs(whole).max()
    assert np.abs(begun - whole).max() > 1e-2 * np.abs(whole).max()


def test_solver_without_the_two_parts():
    solver = Solver.create_solver(Solver.MethodType.SEM, Solver.ImplemType.MAKUTU, Solver.MeshType.UNSTRUCT,
                                  Solver.ModelLocationType.ONNODES, Solver.PhysicType.ACOUSTOELASTIC, 2)
    assert not solver.has_split_forces()
