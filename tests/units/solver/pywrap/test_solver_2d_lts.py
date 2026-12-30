"""2-D acoustic SEM with two-level local time stepping through pyfuntides.

Meshes are small MSH 2.2 quad grids written by the test (rigid outer walls), read with
read_gmsh_2d: a uniform grid, and a grid with two columns half as wide (the fine region).
"""

import kokkos
import numpy as np
import pyfuntides.model as Model
import pyfuntides.solver as Solver
import pytest
from pyfuntides.views import copy_to_device, device_array, to_numpy

pytestmark = pytest.mark.skipif(
    not hasattr(Solver, "create_local_time_step_solver_2d"),
    reason="FUnTiDES built without COMPILE_SEM_2D",
)

ORDER = 2
VP = 1500.0


def write_grid_msh(path, xs, zs):
    """Quad grid on x edges xs and z edges zs, material tag 10, outer edges in line group 1."""
    nx, nz = len(xs), len(zs)
    node = lambda i, j: 1 + i + j * nx  # noqa: E731
    lines = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes", str(nx * nz)]
    lines += [f"{node(i, j)} {xs[i]} 0 {zs[j]}" for j in range(nz) for i in range(nx)]
    lines.append("$EndNodes")
    elems = []
    for i in range(nx - 1):
        elems += [(1, (node(i, 0), node(i + 1, 0))), (1, (node(i, nz - 1), node(i + 1, nz - 1)))]
    for j in range(nz - 1):
        elems += [(1, (node(0, j), node(0, j + 1))), (1, (node(nx - 1, j), node(nx - 1, j + 1)))]
    for j in range(nz - 1):
        for i in range(nx - 1):
            elems.append((3, (node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1))))
    lines += ["$Elements", str(len(elems))]
    for k, (etype, nodes) in enumerate(elems, start=1):
        tag = 1 if etype == 1 else 10
        lines.append(f"{k} {etype} 2 {tag} {tag} " + " ".join(map(str, nodes)))
    lines.append("$EndElements")
    path.write_text("\n".join(lines) + "\n")


def read_model(path, order=ORDER):
    data = Model.read_gmsh_2d(str(path), order, {10: Model.GmshAcousticMaterial(VP, 1.0)},
                              {1: Model.BoundaryFlag.InteriorNode})
    return Model.ModelUnstruct_f32_i32(data)


@pytest.fixture
def uniform_model(tmp_path):
    p = tmp_path / "uniform.msh"
    write_grid_msh(p, np.arange(0.0, 1001.0, 100.0), np.arange(0.0, 501.0, 100.0))
    return read_model(p)


@pytest.fixture
def narrow_model(tmp_path):
    """Two 50 m columns between 100 m columns: their stable step is about half."""
    xs = np.concatenate([np.arange(0.0, 401.0, 100.0), [450.0, 500.0], np.arange(600.0, 1001.0, 100.0)])
    p = tmp_path / "narrow.msh"
    write_grid_msh(p, xs, np.arange(0.0, 501.0, 100.0))
    return read_model(p)


def lts_solver(model, order=ORDER):
    s = Solver.create_local_time_step_solver_2d(order, Solver.ModelLocationType.ONELEMENTS)
    s.compute_fe_init(model)
    return s


def global_solver(model, order=ORDER):
    s = Solver.create_solver(Solver.MethodType.SEM, Solver.ImplemType.MAKUTU, Solver.MeshType.UNSTRUCT,
                             Solver.ModelLocationType.ONELEMENTS, Solver.PhysicType.ACOUSTIC, order, dim=2)
    s.compute_fe_init(model)
    return s


def ricker(f0, t0, dt, n):
    a = (np.pi * f0 * (np.arange(n) * dt - t0)) ** 2
    return ((1 - 2 * a) * np.exp(-a)).astype(np.float32)


def sourced_data(model, samples, element):
    npe = model.get_number_of_points_per_element()
    term, elem, weights = device_array([1, len(samples)]), device_array([1], kokkos.int32), device_array([1, npe])
    copy_to_device(term, samples[np.newaxis, :])
    copy_to_device(elem, element)
    copy_to_device(weights, 1.0 / npe)
    n = model.get_number_of_nodes()
    return Solver.SEMsolverDataAcoustic(Solver.WavefieldAcoustic(device_array([n]), device_array([n])),
                                        Solver.RhsAcoustic(term, elem, weights))


def run(solver, data, dt, steps):
    for n in range(steps):
        solver.compute_one_step(dt, n, data)
        data.swap_wavefields()
    return to_numpy(data.get_current_field(0)).copy()


def global_limit(solver, n, iterations=300):
    """2 / sqrt(lambda_max(M^-1 K)) by power iteration through apply_stiffness."""
    m = to_numpy(solver.get_mass_matrix()).copy()
    x = np.random.default_rng(1).standard_normal(n).astype(np.float32)
    u, ku = device_array([n]), device_array([n])
    lam = 0.0
    for _ in range(iterations):
        x /= np.linalg.norm(x)
        copy_to_device(u, (x / np.sqrt(m)).astype(np.float32))
        solver.apply_stiffness(u, ku)
        y = to_numpy(ku) / np.sqrt(m)
        lam = float(x @ y)
        x = y.astype(np.float32)
    return 2.0 / np.sqrt(lam)


def element_ratios(model):
    """min GLL spacing / vp per element (partition diagnostic with cfl = 1)."""
    return Solver.build_sem2d_local_time_step_plan(model, 1.0, 1e-9)["estimate"]


def test_factory_type_and_plan(uniform_model):
    s = lts_solver(uniform_model)
    assert isinstance(s, Solver.Solver)
    assert type(s).__name__ == "SEMsolver2DLocalTimeStep_Q2_onelements"
    assert s.order == ORDER and not s.model_on_nodes
    dt = 0.5 * float(element_ratios(uniform_model).min())
    s.configure_local_time_step(dt, 1.0)  # estimates = 2 dt: no fine element
    plan = s.get_local_time_step_plan()
    assert plan["coarse_dt"] == pytest.approx(dt) and plan["fine_dt"] == pytest.approx(dt / 2)
    assert len(plan["fine_elements"]) == 0
    assert len(plan["coarse_elements"]) == uniform_model.get_number_of_elements()
    with pytest.raises(ValueError):
        Solver.create_local_time_step_solver_2d(42)
    with pytest.raises(ValueError):  # dt must be the configured macro step
        s.compute_one_step(dt / 2, 0, sourced_data(uniform_model, np.zeros(4, np.float32), 0))


def test_sourced_without_fine_region_equals_global(uniform_model):
    n = uniform_model.get_number_of_nodes()
    lts, glob = lts_solver(uniform_model), global_solver(uniform_model)
    dt = 0.8 * global_limit(lts, n)
    lts.configure_local_time_step(dt, 100.0)  # every estimate above dt: no fine region
    assert len(lts.get_local_time_step_plan()["fine_elements"]) == 0
    steps, f0, t0 = 150, 8.0, 0.15
    # LTS: source sampled at dt/2 (sample 2n = t_n); global: at dt
    a = run(lts, sourced_data(uniform_model, ricker(f0, t0, dt / 2, 2 * steps), 22), dt, steps)
    b = run(glob, sourced_data(uniform_model, ricker(f0, t0, dt, steps), 22), dt, steps)
    assert np.abs(b).max() > 0
    np.testing.assert_allclose(a, b, atol=1e-5 * np.abs(b).max())


def test_all_fine_equals_global_at_half_step(uniform_model):
    n = uniform_model.get_number_of_nodes()
    lts, glob = lts_solver(uniform_model), global_solver(uniform_model)
    dt = 1.2 * global_limit(lts, n)  # unstable for global Verlet, stable at dt/2
    ratio = float(element_ratios(uniform_model).min())
    lts.configure_local_time_step(dt, 0.75 * dt / ratio, 0.0)  # every element fine, nu = 0
    assert len(lts.get_local_time_step_plan()["fine_elements"]) == uniform_model.get_number_of_elements()
    steps = 120
    samples = ricker(8.0, 0.15, dt / 2, 2 * steps)
    a = run(lts, sourced_data(uniform_model, samples, 22), dt, steps)
    b = run(glob, sourced_data(uniform_model, samples, 22), dt / 2, 2 * steps)
    m = to_numpy(glob.get_mass_matrix())
    err = np.sqrt(np.sum(m * (a - b) ** 2) / np.sum(m * b**2))
    assert err < 2e-5


def test_local_step_beyond_global_limit(narrow_model):
    """The macro step exceeds the global limit: global Verlet diverges, the LTS keeps its
    modified energy; only the narrow columns advance at the fine step."""
    model = narrow_model
    n, ne = model.get_number_of_nodes(), model.get_number_of_elements()
    lts = lts_solver(model)
    lim = global_limit(lts, n)
    ratios = element_ratios(model)
    cfl = lim / float(ratios.min())  # calibrated: estimate of the narrow elements = lim
    dt = 1.4 * lim
    lts.configure_local_time_step(dt, cfl)
    plan = lts.get_local_time_step_plan()
    fine = np.asarray(plan["fine_elements"])
    assert 0 < len(fine) < ne
    np.testing.assert_allclose(ratios[fine], ratios.min(), rtol=1e-4)  # the narrow columns only

    # Spectral check of the modified operator B through apply_effective_stiffness
    m = to_numpy(lts.get_mass_matrix()).copy()
    x = np.random.default_rng(2).standard_normal(n).astype(np.float32)
    u, bu = device_array([n]), device_array([n])
    for _ in range(300):
        x /= np.linalg.norm(x)
        copy_to_device(u, (x / np.sqrt(m)).astype(np.float32))
        lts.apply_effective_stiffness(u, bu)
        y = to_numpy(bu) / np.sqrt(m)
        lam_b = float(x @ y)
        x = y.astype(np.float32)
    assert dt < 2.0 / np.sqrt(lam_b)

    xs = np.array([model.node_coord(i, 0) for i in range(n)])
    zs = np.array([model.node_coord(i, 2) for i in range(n)])
    p0 = np.exp(-((xs - 300.0) ** 2 + (zs - 250.0) ** 2) / (2 * 60.0**2)).astype(np.float32)

    def initial_state():
        prev, cur = device_array([n]), device_array([n])
        copy_to_device(cur, p0)
        rhs = Solver.RhsAcoustic(device_array([0, 0]), device_array([0], kokkos.int32), device_array([0, 0]))
        return Solver.SEMsolverDataAcoustic(Solver.WavefieldAcoustic(prev, cur), rhs)

    data = initial_state()
    lts.initialize_previous_field(data)
    e0 = lts.discrete_energy(data)
    assert e0 > 0
    p = run(lts, data, dt, 400)
    assert np.isfinite(p).all() and np.abs(p).max() < 2 * np.abs(p0).max()
    assert lts.discrete_energy(data) == pytest.approx(e0, rel=1e-4)

    glob = global_solver(model)
    g = initial_state()
    lts.initialize_previous_field(g)  # same start; the global run then diverges at dt
    with np.errstate(all="ignore"):
        q = run(glob, g, dt, 200)
    assert not np.isfinite(q).all() or np.abs(q).max() > 1e3 * np.abs(p0).max()


@pytest.mark.parametrize("cut", ["through the fine region", "beside the fine region"])
def test_two_parts_give_the_steps_of_the_whole_mesh(tmp_path, cut):
    """Mesh in two parts, the shared nodes summed here as two MPI ranks would: same fields as on the whole mesh.

    Beside the fine region, the shared nodes are fine on one part only: the other one needs extra_fine_nodes.
    """
    xs = np.concatenate([np.arange(0.0, 401.0, 100.0), [450.0, 500.0], np.arange(600.0, 1001.0, 100.0)])
    write_grid_msh(tmp_path / "narrow.msh", xs, np.arange(0.0, 501.0, 100.0))
    whole = Model.read_gmsh_2d(str(tmp_path / "narrow.msh"), ORDER, {10: Model.GmshAcousticMaterial(VP, 1.0)},
                               {1: Model.BoundaryFlag.InteriorNode})
    model = Model.ModelUnstruct_f32_i32(whole)
    ne, n = model.get_number_of_elements(), model.get_number_of_nodes()
    nodes = np.array([[model.global_node_index(e, i, 0, k) for k in range(ORDER + 1) for i in range(ORDER + 1)]
                      for e in range(ne)])
    x, z = (np.array([model.node_coord(i, a) for i in range(n)]) for a in (0, 2))
    height, side = z[nodes].mean(axis=1), x[nodes].mean(axis=1)
    owner = ((height > 200.0) if cut.startswith("through") else (side > 400.0)).astype(np.int32)

    reference = lts_solver(model)
    limit = global_limit(reference, n)
    cfl, dt, steps = limit / float(element_ratios(model).min()), 1.4 * limit, 200
    reference.configure_local_time_step(dt, cfl)
    samples = ricker(8.0, 0.15, dt / 2, 2 * steps)
    source = int(np.flatnonzero((side == 425.0) & (height == 150.0))[0])            # in the fine region
    expected = run(reference, sourced_data(model, samples, source), dt, steps)

    parts = [Model.extract_partition(whole, owner, r, 2) for r in range(2)]
    models = [Model.ModelUnstruct_f32_i32(p.data) for p in parts]
    shared = [np.asarray(p.shared_nodes[1 - r]) for r, p in enumerate(parts)]
    solvers = [lts_solver(m) for m in models]

    def add(views):
        """Sum of the shared nodes of one view per part."""
        values = [to_numpy(v).copy() for v in views]
        total = values[0][shared[0]] + values[1][shared[1]]
        for v, a, s in zip(views, values, shared):
            a[s] = total
            copy_to_device(v, a)

    add([s.get_mass_matrix() for s in solvers])
    fine = [np.isin(np.arange(m.get_number_of_nodes()),
                    Solver.build_sem2d_local_time_step_plan(m, cfl, dt)["fine_nodes"]) for m in models]
    extra = [s[fine[1 - r][shared[1 - r]] & ~fine[r][s]] for r, s in enumerate(shared)]
    assert (sum(len(e) for e in extra) > 0) == cut.startswith("beside")
    for s, e in zip(solvers, extra):
        s.configure_local_time_step(dt, cfl, extra_fine_nodes=e.tolist())
        assert set(e) <= set(s.get_local_time_step_plan()["fine_nodes"])
    data = []
    for r, (m, p) in enumerate(zip(models, parts)):
        local = np.flatnonzero(np.asarray(p.elements) == source)
        data.append(sourced_data(m, samples if local.size else 0 * samples, int(local[0]) if local.size else 0))
    corrections = [device_array([m.get_number_of_nodes()]) for m in models]
    for t in range(steps):
        for s, d in zip(solvers, data):
            s.compute_uncorrected_forces(dt, t, d)
        add([s.get_force_vector(0) for s in solvers])
        for s, d, c in zip(solvers, data, corrections):
            s.compute_fine_correction(t, d, c)
        add(corrections)
        for s, d, c in zip(solvers, data, corrections):
            s.add_fine_correction(c)
            s.update_solution_forward(dt, d)
            d.swap_wavefields()
    assert np.abs(expected).max() > 0
    for p, d in zip(parts, data):
        np.testing.assert_allclose(to_numpy(d.get_current_field(0)), expected[np.asarray(p.nodes)],
                                   atol=2e-5 * np.abs(expected).max())


def test_extra_fine_nodes_are_checked(uniform_model):
    solver = lts_solver(uniform_model)
    with pytest.raises(ValueError):
        solver.configure_local_time_step(1e-3, 1.0, extra_fine_nodes=[uniform_model.get_number_of_nodes()])
