# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

ERF (Energy Research and Forecasting) is an atmospheric modeling code for mesoscale weather simulation and wind energy applications. It's built on the AMReX framework for massively parallel block-structured adaptive mesh refinement and uses Kokkos for performance portability across CPUs, GPUs (CUDA, HIP), and other accelerators.

## Build System

ERF supports both CMake and GNU Make build systems.

### CMake (Recommended)

**Quick build with default settings (CPU):**
```bash
ERF_HOME=$(pwd) ./Build/cmake_with_kokkos_many.sh
```

**Build with specific backends:**
- CUDA: `ERF_HOME=$(pwd) ./Build/cmake_with_kokkos_many_cuda.sh`
- HIP: `ERF_HOME=$(pwd) ./Build/cmake_with_kokkos_many_hip.sh`
- SYCL: `ERF_HOME=$(pwd) ./Build/cmake_with_kokkos_many_sycl.sh`

**Manual CMake configuration:**
```bash
cmake -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DERF_ENABLE_MPI=ON \
  -DERF_ENABLE_RRTMGP=ON \
  -DERF_ENABLE_NETCDF=ON
cmake --build build --parallel
cmake --install build --prefix install
```

**Key CMake options:**
- `ERF_ENABLE_MPI=ON` - Enable MPI parallelism (almost always needed)
- `ERF_ENABLE_RRTMGP=ON` - Enable RRTMGP radiation model (requires Kokkos and NetCDF)
- `ERF_ENABLE_NETCDF=ON` - Enable NetCDF for I/O
- `ERF_ENABLE_NOAHMP=ON` - Enable Noah-MP land surface model (requires NetCDF and Fortran)
- `ERF_ENABLE_PARTICLES=ON` - Enable Lagrangian particle tracking
- `ERF_ENABLE_FFT=ON` - Enable FFT support for terrain-following coordinates
- `ERF_ENABLE_CUDA=ON`, `ERF_ENABLE_HIP=ON`, `ERF_ENABLE_SYCL=ON` - GPU backends

### GNU Make

Build in an Exec directory:
```bash
cd Exec/RegTests/<test_name>
make -j
```

Control features with environment variables or command line:
```bash
make USE_RRTMGP=TRUE USE_NETCDF=TRUE USE_MPI=TRUE COMP=gnu -j
```

**Key Make variables:**
- `USE_MPI=TRUE` - Enable MPI
- `USE_RRTMGP=TRUE` - Enable RRTMGP radiation (implies `USE_KOKKOS=TRUE` and `USE_NETCDF=TRUE`)
- `USE_NOAHMP=TRUE` - Enable Noah-MP (implies `USE_NETCDF=TRUE`)
- `USE_CUDA=TRUE`, `USE_HIP=TRUE`, `USE_SYCL=TRUE`, `USE_OMP=TRUE` - Backend selection (at most one)
- `COMP=gnu|intel|llvm|...` - Compiler selection

## Testing

### Unit Tests (GoogleTest)

Build and run unit tests:
```bash
# Serial tests only
cmake -S . -B build-unit \
  -DCMAKE_BUILD_TYPE=Debug \
  -DERF_ENABLE_UNIT_TESTS=ON \
  -DERF_ENABLE_MPI=OFF
cmake --build build-unit --parallel
ctest --test-dir build-unit -L unit --output-on-failure

# Both unit and regression tests
cmake -S . -B build-tests \
  -DCMAKE_BUILD_TYPE=Debug \
  -DERF_ENABLE_TESTS=ON \
  -DERF_ENABLE_MPI=ON
cmake --build build-tests --parallel
ctest --test-dir build-tests -L unit --output-on-failure
```

**Running specific tests:**
```bash
# List all tests
ctest --test-dir build-unit -N

# Run a specific test
ctest --test-dir build-unit -R test_name --output-on-failure

# Run tests with specific label
ctest --test-dir build-unit -L unit --output-on-failure
```

### Regression Tests

Regression tests are located in `Exec/RegTests/` and `Exec/CanonicalTests/`. Each test has an `inputs` file specifying the problem configuration.

```bash
# Run from install directory
cd install/bin
mpiexec -n 4 ./erf_exec ../../Exec/CanonicalTests/ABL/inputs_most
```

## Code Architecture

### Core Components

**Main ERF class (`Source/ERF.H`, `Source/ERF.cpp`):**
- Derives from `amrex::AmrCore` for AMR functionality
- Manages time integration, refinement, I/O, and physics couplings
- Key methods: `InitData()`, `Evolve()`, `Advance()`, `MakeNewLevelFromScratch()`

**State Variables (`Source/ERF_IndexDefines.H`):**
- Conserved variables are density-weighted: `Rho`, `RhoTheta`, `RhoKE`, `RhoScalar`, moisture variables (`RhoQ1-RhoQ11`)
- `NVAR_max` determines maximum number of state components
- Compile-time configuration via preprocessor defines for dust scalars (`ERF_NUM_DUST_SCALARS`) and fire smoke (`ERF_USE_FIRE`)

**Data Structures (`Source/DataStructs/`):**
- `SolverChoice` - Runtime parameters for physics, numerics, turbulence models
- `InputSoundingData` - Initial/boundary conditions from sounding profiles
- `TurbStruct`, `DiffStruct`, `AdvStruct`, etc. - Configuration for submodels

### Physics Modules

Located in `Source/`:
- `BoundaryConditions/` - Lateral and vertical boundary conditions, including terrain-following coordinates
- `Diffusion/` - Explicit and implicit diffusion operators
- `Advection/` - Advection schemes (upwind, WENO, etc.)
- `TimeIntegration/` - RK2, RK3 time stepping
- `PBL/` - Planetary boundary layer models (MYNN, YSU, native SHOC)
- `Microphysics/` - Cloud microphysics (Kessler, SAM, Morrison, etc.)
- `Radiation/` - RRTMGP radiative transfer (Kokkos-based)
- `LandSurfaceModel/` - Noah-MP land surface coupling
- `SurfaceCoupling/` - MOST (Monin-Obukhov similarity theory) for surface fluxes
- `WindFarmParametrization/` - Wind turbine models (EWP, Fitch, SimpleAD)
- `Coupling/` - External coupling interfaces (WW3, land surface, etc.)

### Terrain-Following Coordinates

ERF uses a terrain-following (sigma) coordinate system with map factors for geometric transformations. Map factors account for the terrain slope and are applied in:
- Advection terms (`Source/Advection/`)
- Diffusion operators (`Source/Diffusion/`)
- Boundary conditions (`Source/BoundaryConditions/`)
- LES stress tensor (`Source/SourceTerms/`)

**Key files:**
- `Source/ERF_TerrainMetrics.cpp` - Map factor computation
- `Source/Utils/ERF_ComputeStress.cpp` - LES filter width with map factors

### Problem Setup

Each test case has a `prob.cpp` file (e.g., `Exec/RegTests/<test>/prob.cpp`) that specifies:
- Initial conditions via `erf_init_dens_hse()` and other initialization functions
- Problem-specific parameters read from the `inputs` file
- Custom boundary conditions or forcing

The base problem interface is in `Source/Prob/`.

## Development Workflow

### Code Style

- 4 spaces for indentation (no tabs)
- Curly braces required for all control flow blocks
- Member variables prefixed with `m_`
- Space after function name in declarations/definitions: `void MyFunction (args)`
- Use `.clang-format` and `.clang-tidy` configurations in the repository root

### Git Workflow

- Main development branch: `development`
- Create feature branches from `development`
- Pull requests are squashed on merge - ensure PR title and description are clear
- Monthly tagged releases on the first workday of each month

### Key Dependencies

**Submodules** (must be initialized):
- `Submodules/AMReX` - Core AMR framework (required)
- `Submodules/kokkos` - Performance portability layer (required for RRTMGP)
- `Submodules/RRTMGP` - Radiation model (optional, needs Kokkos)
- `Submodules/Noah-MP` - Land surface model (optional, needs NetCDF and Fortran)
- `Submodules/googletest` - Unit testing framework
- `Submodules/WW3` - WaveWatch III coupling (optional)

**External dependencies:**
- MPI (nearly always required)
- NetCDF (required for most real-world applications, file I/O)
- HDF5 (usually comes with NetCDF)

Initialize all submodules:
```bash
git submodule update --init --recursive
```

## Common Development Tasks

**Add a new regression test:**
1. Create directory in `Exec/RegTests/<TestName>/`
2. Add `prob.cpp`, `prob.H`, and `inputs` file
3. Optionally add `CMakeLists.txt` and `GNUmakefile`

**Add a new unit test:**
1. Add test case to appropriate file in `Tests/Unit/`
2. Rebuild with `ERF_ENABLE_UNIT_TESTS=ON`
3. Verify with `ctest --test-dir build-unit -N`

**Modify physics:**
1. Identify relevant module in `Source/`
2. For kernel code (device execution), use `AMREX_GPU_DEVICE`, `ParallelFor`, etc.
3. Add new runtime parameters to `Source/DataStructs/ERF_DataStruct.H` and read in `Source/ERF_Constructors.cpp`
4. Update relevant tests in `Exec/RegTests/` or `Tests/Unit/`

**Working with map factors:**
- Map factors are stored in `z_phys_nd` (node-centered) and derived arrays
- Access via `detJ` (cell-centered Jacobian)
- Apply in advection: multiply fluxes by appropriate face-centered map factors
- Apply in diffusion: include metric terms in operators

## Running ERF

**Basic execution:**
```bash
mpiexec -n <nprocs> ./erf_exec inputs_file
```

**Common input parameters** (in `inputs` file):
```
max_step = 1000           # Maximum number of time steps
stop_time = 3600.0        # Simulation end time (seconds)

amr.n_cell = 64 64 128    # Grid resolution
amr.max_level = 1         # Number of AMR levels (0 = single level)

erf.pbl_type = MYNN25     # PBL model (None, MYNN25, YSU, NATIVE_SHOC)
erf.use_gravity = true
erf.use_coriolis = true

erf.plot_file_1 = plt     # Plotfile prefix
erf.plot_int_1 = 10       # Plotfile output interval
```

## Documentation

- Full documentation: https://erf.readthedocs.io
- Doxygen API docs: https://erf-model.github.io/docs/
- Getting Started: `Docs/sphinx_doc/GettingStarted.rst`
- Unit Test Guide: `Docs/sphinx_doc/UnitTests.rst`

## Important Notes

- ERF uses AMReX's GPU abstraction - device code must use AMReX macros (`AMREX_GPU_DEVICE`, `ParallelFor`)
- At most one parallel backend can be enabled (OMP, CUDA, HIP, or SYCL)
- RRTMGP radiation requires Kokkos and NetCDF
- Noah-MP requires Fortran compiler and NetCDF
- When adding new conserved variables, update `NVAR_max` and indexing in `ERF_IndexDefines.H`
- Map factors are essential for terrain-following coordinates - ensure they're applied correctly in new code

