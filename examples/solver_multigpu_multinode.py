#!/usr/bin/env python3
"""
FUnTiDES: Multi-GPU & Multi-Node Acoustic Wave Simulation
=========================================================
"""

import argparse
import os
import sys
import time
import socket
import numpy as np
from mpi4py import MPI
import matplotlib.pyplot as plt

comm = MPI.COMM_WORLD
rank = comm.Get_rank()
size = comm.Get_size()

def get_local_rank():
    if "SLURM_LOCALID" in os.environ: return int(os.environ["SLURM_LOCALID"])
    if "OMPI_COMM_WORLD_LOCAL_RANK" in os.environ: return int(os.environ["OMPI_COMM_WORLD_LOCAL_RANK"])
    if "MV2_COMM_WORLD_LOCAL_RANK" in os.environ: return int(os.environ["MV2_COMM_WORLD_LOCAL_RANK"])
    return rank % 2

local_rank = get_local_rank()

os.environ["KOKKOS_DEVICE_ID"] = str(local_rank)
os.environ["CUDA_VISIBLE_DEVICES"] = str(local_rank)
os.environ["HIP_VISIBLE_DEVICES"] = str(local_rank)

import kokkos
import pyfuntides.model as Model
import pyfuntides.solver as Solver
from pyfuntides.views import copy_to_device, device_array, from_numpy, to_numpy

Partitioner = Model.CartesianXPartitioner_f32_i32
Params = Model.CartesianParams_f32_i32
Builder = Model.CartesianStructBuilder_f32_i32_O2

class GhostExchanger:
    def __init__(self, nx, ny, nz):
        self.comm = MPI.COMM_WORLD
        self.rank = self.comm.Get_rank()
        self.size = self.comm.Get_size()

        indices_left = []
        indices_right = []

        nx_val, ny_val, nz_val = int(nx), int(ny), int(nz)

        for k in range(nz_val):
            for j in range(ny_val):
                indices_left.append(0 + j * nx_val + k * nx_val * ny_val)
                indices_right.append((nx_val - 1) + j * nx_val + k * nx_val * ny_val)

        # Face node indices and exchange buffer, in device memory: the shared values are packed
        # on the device and only the buffer is copied to and from the host.
        self.idx_l = from_numpy(np.array(indices_left, dtype=np.int32))
        self.idx_r = from_numpy(np.array(indices_right, dtype=np.int32))
        self.buf_size = len(indices_left)
        self.buffer = device_array([self.buf_size], kokkos.float32)

    def _exchange(self, field, face_indices, neighbour):
        """Add to the face nodes of field the values the neighbour rank holds at the same nodes."""
        Solver.gather_nodes(field, face_indices, self.buffer)
        recv_buf = np.zeros(self.buf_size, dtype=np.float32)
        self.comm.Sendrecv(sendbuf=to_numpy(self.buffer), dest=neighbour, recvbuf=recv_buf, source=neighbour)
        copy_to_device(self.buffer, recv_buf)
        Solver.scatter_add_nodes(field, face_indices, self.buffer)

    def sync_accumulate(self, field):
        if self.rank < self.size - 1:
            self._exchange(field, self.idx_r, self.rank + 1)
        if self.rank > 0:
            self._exchange(field, self.idx_l, self.rank - 1)

def save_snapshot_distributed(field, nx, ny, nz, t, output_dir):
    t_io_start = time.time()
    try:
        local_3d = field.reshape((nx, ny, nz), order='F')
    except Exception as e:
        if rank == 0: print(f"Reshape failed: {e}", flush=True)
        return 0.0

    if rank == 0:
        valid_view = local_3d
    else:
        valid_view = local_3d[1:, :, :]

    mid_z = nz // 2
    local_slice_xy = np.array(valid_view[:, :, mid_z], copy=True)
    blocks = comm.gather(local_slice_xy, root=0)

    if rank == 0:
        full_slice = np.concatenate(blocks, axis=0)
        slice_plot = full_slice.T
        plt.figure(figsize=(12, 4))
        vm = np.max(np.abs(slice_plot))
        if vm < 1e-6: vm = 1e-6
        plt.imshow(slice_plot, cmap='seismic', vmin=-vm, vmax=vm, origin='lower', aspect='auto')
        plt.colorbar(label="Pressure")
        plt.title(f"Wavefield at Step {t}")
        plt.xlabel("X (Global)")
        plt.ylabel("Y")
        filename = os.path.join(output_dir, f"snap_{t:05d}.png")
        plt.savefig(filename, bbox_inches='tight', dpi=100)
        plt.close()
        print(f"  -> Saved {filename}", flush=True)

    return time.time() - t_io_start

def run_simulation(args):

    # --- START INIT TIMER ---
    t_init_start = time.time()

    H_SIZE = 5.0

    if rank == 0:
        print(f"--- FUnTiDES Benchmark ({args.type_scaling}) ---", flush=True)
        print(f"Ranks (GPUs):    {size}", flush=True)
        print(f"Target Elements: {args.ex} x {args.ey} x {args.ez}", flush=True)
        if not args.benchmark:
            os.makedirs("snapshots", exist_ok=True)

    global_params = Params()
    global_params.order = 2
    global_params.ex = args.ex
    global_params.ey = args.ey
    global_params.ez = args.ez
    global_params.lx = args.ex * H_SIZE
    global_params.ly = args.ey * H_SIZE
    global_params.lz = args.ez * H_SIZE
    global_params.is_model_on_nodes = False
    global_params.is_elastic = False

    partitioner = Partitioner()
    local_params = partitioner.partition(global_params, rank, size)

    # Verify Partition
    local_ex = local_params.ex
    partition_info = comm.gather(local_ex, root=0)
    if rank == 0:
        total_ex = sum(partition_info)
        if total_ex != args.ex:
            print(f"ERROR: Partition mismatch {total_ex} != {args.ex}", flush=True)
            comm.Abort(1)

    # Global domain: boundary nodes are classified against it, so that the faces shared with the
    # neighbour ranks are interior faces, not damping boundaries.
    builder = Builder(local_params.ex, local_params.lx, local_params.ey, local_params.ly, local_params.ez, local_params.lz,
                      False, False, local_params.origin_x, local_params.origin_y, local_params.origin_z,
                      global_lx=global_params.lx, global_ly=global_params.ly, global_lz=global_params.lz)
    mesh = builder.get_model()

    solver = Solver.create_solver(Solver.MethodType.SEM, Solver.ImplemType.MAKUTU, Solver.MeshType.STRUCT, Solver.ModelLocationType.ONELEMENTS, Solver.PhysicType.ACOUSTIC, 2)

    solver.compute_fe_init(mesh)
    mass_matrix = solver.get_mass_matrix()

    nx = int(local_params.ex * 2 + 1)
    ny = int(local_params.ey * 2 + 1)
    nz = int(local_params.ez * 2 + 1)
    n_nodes_local = int(mesh.get_number_of_nodes())
    n_elem = int(mesh.get_number_of_elements())

    exchanger = GhostExchanger(nx, ny, nz)
    exchanger.sync_accumulate(mass_matrix)
    # The absorbing terms of the boundary faces are also assembled per rank: sum them on the
    # nodes shared by two ranks (edges of the interface on the y and z boundaries).
    exchanger.sync_accumulate(solver.get_damping_matrix(0))

    # Views in the memory space and layout of the bindings (zero-filled)
    kk_prev = device_array([n_nodes_local], kokkos.float32)
    kk_curr = device_array([n_nodes_local], kokkos.float32)

    wavefield = Solver.WavefieldAcoustic(kk_prev, kk_curr)

    n_rhs = 1
    kk_rhs_t = device_array([n_rhs, args.steps], kokkos.float32)
    kk_rhs_e = device_array([n_rhs], kokkos.int32)
    kk_rhs_w = device_array([n_rhs, 27], kokkos.float32)

    t_axis = np.linspace(0, 1.0, args.steps)
    f0 = 5.0
    t_peak = 0.15 + (rank * 0.05)
    src_val = (1 - 2*(np.pi*f0*(t_axis-t_peak))**2) * np.exp(-(np.pi*f0*(t_axis-t_peak))**2)
    copy_to_device(kk_rhs_t, src_val.astype(np.float32)[np.newaxis, :])
    lex = local_params.ex
    ley = local_params.ey
    lez = local_params.ez
    center_idx = (lex // 2) + (ley // 2) * lex + (lez // 2) * lex * ley
    copy_to_device(kk_rhs_e, center_idx)
    copy_to_device(kk_rhs_w, 1.0 / 27.0)

    rhs = Solver.RhsAcoustic(kk_rhs_t, kk_rhs_e, kk_rhs_w)
    data = Solver.SEMsolverDataAcoustic(wavefield, rhs)

    # Sync before loop
    comm.Barrier()

    # --- END INIT TIMER ---
    t_init_duration = time.time() - t_init_start

    # --- Loop ---
    dt = 0.0005
    total_compute_time = 0.0
    total_io_time = 0.0

    if rank == 0:
        print(f"Initialization done in {t_init_duration:.4f}s. Starting loop...", flush=True)

    for t in range(args.steps):

        # === COMPUTE TIMER START ===
        t_c_start = time.time()

        solver.compute_forces(dt, t, data)
        force_vec = solver.get_force_vector(0)
        exchanger.sync_accumulate(force_vec)
        solver.update_solution_forward(dt, data)

        # MPI sync acts as fence
        total_compute_time += (time.time() - t_c_start)
        # === COMPUTE TIMER END ===

        if not args.benchmark and t % 100 == 0:
            if rank == 0: print(f"Step {t}", flush=True)
            active_field = to_numpy(kk_curr)
            # IO function has its own internal timer
            t_io = save_snapshot_distributed(active_field, nx, ny, nz, t, "snapshots")
            total_io_time += t_io
        elif t % 50 == 0 and rank == 0:
            print(".", end="", flush=True)

        data.swap_wavefields()

    comm.Barrier()

    # --- Reporting & CSV ---
    if rank == 0:
        total_wall_time = t_init_duration + total_compute_time + total_io_time

        print("\n" + "="*40, flush=True)
        print(f"RESULTS ({args.type_scaling} scaling)", flush=True)
        print("="*40, flush=True)
        print(f"Init Time      : {t_init_duration:.4f} s", flush=True)
        print(f"Compute Time   : {total_compute_time:.4f} s", flush=True)
        print(f"I/O Plot Time  : {total_io_time:.4f} s", flush=True)
        print(f"Total Wall     : {total_wall_time:.4f} s", flush=True)
        print("="*40, flush=True)

        # Write to CSV
        csv_file = f"results_{args.type_scaling}.csv"
        file_exists = os.path.isfile(csv_file)

        with open(csv_file, "a") as f:
            if not file_exists:
                f.write("gpus,global_ex,ey,ez,steps,t_init,t_compute,t_io,t_total\n")
            f.write(f"{size},{args.ex},{args.ey},{args.ez},{args.steps},"
                    f"{t_init_duration:.5f},{total_compute_time:.5f},{total_io_time:.5f},{total_wall_time:.5f}\n")

        print(f"Data appended to {csv_file}", flush=True)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ex", type=int, default=400, help="Global Elements X")
    parser.add_argument("--ey", type=int, default=300, help="Global Elements Y")
    parser.add_argument("--ez", type=int, default=300, help="Global Elements Z")
    parser.add_argument("--steps", type=int, default=1500, help="Time steps")
    parser.add_argument("--benchmark", action="store_true", help="Disable plotting")
    parser.add_argument("--type-scaling", type=str, default="custom", help="Label for CSV (weak/strong)")
    args = parser.parse_args()

    kokkos.initialize()
    try:
        run_simulation(args)
    finally:
        kokkos.finalize()

if __name__ == "__main__":
    main()
