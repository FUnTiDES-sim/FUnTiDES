# FUnTiDES: Fast Unstructured Time Dynamic Equation Solver

FUnTiDES (Fast Unstructured Time Dynamic Equation Solver) is a high-performance computational library designed to simulate 2D and 3D wave propagation. By solving acoustic and elastic wave equations using a high-order Spectral Element Method (SEM), it handles the massive computational demands of real-world scientific simulations with exceptional accuracy. Designed primarily for use via its Python bindings, FUnTiDES combines a flexible, user-friendly Python interface with a heavily optimized, performance-portable C++ backend (powered by Kokkos) for modern High-Performance Computing (HPC) architectures.

## Included Applications

The current implementation includes proxy applications for solving the 2nd-order acoustic wave equation in 2D and 3D:

  - **SEM (Spectral Element Method)**
    A benchmark designed to simulate wave propagation using SEM, a Galerkin-based finite element method for solving partial differential equations (PDEs).

A key feature of these proxy applications is their adaptability to different programming models and HPC architectures. They are also easy to build and run, making them accessible to both researchers and developers.

## CMake Options

The following options can be used to configure your build:

| Option                     | Description                                                                        |
|----------------------------|------------------------------------------------------------------------------------|
| `COMPILE_SEM`              | Enable compilation of the SEM proxy (default: ON)                                  |
| `COMPILE_ACOUSTIC`         | Compile the acoustic solvers and differentiators (default: ON)                     |
| `COMPILE_ELASTIC`          | Compile the elastic solvers and differentiators (default: ON)                      |
| `COMPILE_ACOUSTOELASTIC`   | Compile the acousto-elastic SEM solver (default: ON, needs acoustic and elastic)   |
| `ENABLE_PYWRAP`            | Enable Python bindings via pybind11 (experimental)                                 |
| `ENABLE_COVERAGE`          | Enable Code coverage. Does not work with device enable                             |
| `FUNTIDES_ENABLE_TESTS`    | Build unit tests and benchmarks (default: OFF). Needs Google Benchmark from the TPL |
| `CMAKE_INSTALL_PREFIX`     | Where to install FUnTiDES (default: `<build>/install`)                             |
| `MAX_SOLVER_ORDER`         | Max polynomial order generated for solvers (reduces compile time & binary size)    |
| `MAX_DIFFERENTIATOR_ORDER` | Max polynomial order generated for differentiators (reduces compile time)          |

**Optimizing Build Times:** Because FUnTiDES heavily relies on C++ templates for different polynomial orders (up to order 9 by default), compiling all of them can take time and memory. You can restrict the generation to lower orders if you don't need them:

```sh
cmake .. -DMAX_SOLVER_ORDER=3 -DMAX_DIFFERENTIATOR_ORDER=2
```

*Note: Advanced users can also fine-tune maximum orders per physics using specific variables like `MAX_SOLVER_ACOUSTIC_ORDER`, `MAX_SOLVER_ELASTOACOUSTIC_ORDER`, `MAX_DIFFERENTIATOR_ELASTIC_ORDER`, etc.*

You can also leave out the physics you don't need. An option whose dependencies are off is forced off: without acoustics, the acousto-elastic solver and the DG, DG-SEM and p-adaptive DG methods (acoustic only) are not compiled either; without elastics, the acousto-elastic solver is not compiled. Asking the solver or differentiator factory for a physics left out of the build raises an error, and the unit tests (C++ and Python) of that physics are not run.

```sh
cmake .. -DCOMPILE_ELASTIC=OFF   # acoustic only
```

## Quick Start: Build and Run

### Step 1: Install Third-Party Libraries (TPL)

Before compiling the main project, you must install the required dependencies via the FUnTiDES-TPL repository.

```sh
# Clone the TPL repository
git clone https://github.com/FUnTiDES-sim/FUnTiDES-TPL.git

# Install TPL for CPU
export FUNTIDES_TPL_INSTALL_DIR=$(pwd)/FUnTiDES-TPL/install
FUnTiDES-TPL/install.sh --prefix=${FUNTIDES_TPL_INSTALL_DIR} --disable-cuda --disable-mpi --no-venv --jobs=$(nproc)
```

For more TPL builds options see `FUnTiDES-TPL/install.sh --help`.

### Step 2: Compile and Install

Once the TPLs are installed and your environment is configured, you can build the applications.

```sh
source FUnTiDES-TPL/setup_env.sh ${FUNTIDES_TPL_INSTALL_DIR}
cd FUnTiDES
mkdir build
cd build
cmake ..
make install
```

### Using FUnTiDES from another CMake project

The installed tree provides a CMake package. Point `CMAKE_PREFIX_PATH` to the
install prefix, then:

```cmake
find_package(funtides REQUIRED)
target_link_libraries(my_app PRIVATE funtides::funtides)
```

`funtides::funtides` brings every component; a single one can be linked instead
(`funtides::model`, `funtides::solver`, `funtides::gradient`, `funtides::io`, ...).

### Step 3: Run Tests & Benchmarks

Tests and benchmarks are built only with `-DFUNTIDES_ENABLE_TESTS=ON` (the TPL must
then be installed without `--skip-tests`).

Unit tests only:

```sh
ctest -LE "benchmark"
```

Benchmarks only, results will be stored in `build/Benchmarking` as a json file:

```sh
ctest -L benchmark
```

Or just all tests:

```sh
ctest
```

The validation of the Python bindings against analytical solutions lives in
`tests/validation` (see [Validation against analytical solutions](#validation-against-analytical-solutions)).
The validation of the `funtides-sem` driver (`make validate`) lives with it in the
FUnTiDES-App repository.

### Step 4: Run Examples

The `funtides-sem` command-line driver and its YAML launcher (`run_funtides.py`) are
provided by the FUnTiDES-App repository, which builds against an installed FUnTiDES.

The Python and MPI examples are provided in the `examples` folder:

```sh
# Run a simple Python cartesian solver example
python3 examples/solver_cartesian.py --ex 100 --ey 100 --ez 100 --order 2

# Run an MPI-distributed Python cartesian solver (requires MPI)
mpirun -n 4 python3 examples/solver_cartesian_mpi.py --ex 200 --snap_interval 20

```

> **Note**: A dedicated python env can be made via TPLs.

## 🐍 Python wrappers

### Prerequisites

To install python requirements:

```bash
pip install -r requirements.txt
```

### Generation

The proxy must be configured with `-DENABLE_PYWRAP=ON` and installed via `make install`.
This will create a *pyfuntides* package in your `install/python` directory which contains both the *solver* and *model* pybind modules.

### Usage

First, extend your `PYTHONPATH` to make the *pyfuntides* and *adios* packages visible.

```bash
export PYTHONPATH=$PYTHONPATH:$MY_INSTALL_DIR/python
```

Note: if *pykokkos* is not in your python environment, also extend your `PYTHONPATH` to make the kokkos package visible.
Some examples on how to use the wrappers are available in the [`examples`](examples/) folder.

### Tests & Benchmarks

**All commands from this section should be executed from the repository root directory\!**

To install dev python packages:

```bash
pip install -r requirements-dev.txt
```

To run python tests (default is using 6 threads):

```bash
pytest -vv -s  tests/units --kokkos-num-threads=12
pytest -vv -s  tests/integration --kokkos-num-threads=12
```

Tests marked `slow` (full simulations, such as the self-adjoint check) are skipped
unless `--run-slow` is given:

```bash
pytest -vv -s tests/integration/test_self_adjoint.py --run-slow --kokkos-num-threads=12
```

#### Validation against analytical solutions

`tests/validation` compares full simulations with closed-form solutions, one case per
method, physics, order and mesh. The cases are marked `slow`:

```bash
# Every case
pytest -vv tests/validation --run-slow --kokkos-num-threads=12
# A subset, selected by case name
pytest -vv tests/validation --run-slow -k "acoustic and order2"
```

The same cases can be run without pytest, filtered by method, physics, mesh or order:

```bash
python3 tests/validation/run_validation.py --list
python3 tests/validation/run_validation.py --method sem dgsem
python3 tests/validation/run_validation.py --physics acoustic --mesh cartesian --order 2
```

To run python benchmarks (default is using 6 threads):

```bash
pytest -vv -s tests/benchmarks --kokkos-num-threads=12
```

To run all python benchmarks (default is using 1,2,4,8,16,32,64 threads):

```bash
python scripts/benchmarks/run_pywrap_benchmarks.py --verbose
```

### Inspecting ADIOS2 Outputs

The `scripts/adios` folder provides Python helpers for BP5 outputs:

```bash
# Inspect the content of a BP5 folder
python ./scripts/adios/inspect_bp5.py <bp_folder>
python ./scripts/adios/inspect_bp5_detailed.py <bp_folder>
```

## Code Coverage

**FUnTiDES** supports code coverage analysis. To enable this feature, set the CMake option `ENABLE_COVERAGE` to `ON` (together with `FUNTIDES_ENABLE_TESTS=ON`).

> **Note:** The application will run significantly slower when this option is enabled. Currently, this feature is fully supported on **CPU** but has not been tested on device-specific code (GPU). Ensure that your **Kokkos** installation was not compiled with CUDA or ROCm/AMD support enabled.

### Running Tests
First, compile the code, then execute the tests using the following command:

```bash
ctest -LE "benchmark" --output-on-failure
```
This command runs all standard tests while excluding benchmarks, which can be time-consuming.

### Generating Reports
To generate a readable **HTML report**, execute the following commands:

```bash
# Capture coverage data
lcov --capture --directory . --output-file coverage.info --ignore-errors inconsistent,source

# Filter out external libraries, tests, and build files
lcov --remove coverage.info '/usr/*' '*/_deps/*' '*/tests/*' '*/buildCov/*' --output-file coverage_cleaned.info --ignore-errors inconsistent,source

# Generate the HTML report
genhtml coverage_cleaned.info \
    --output-directory html_report \
    --ignore-errors inconsistent,source,range \
    --filter missing
```
