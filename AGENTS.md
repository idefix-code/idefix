# Idefix Agent Instructions

## Build & Run

- **Required env var**: `IDEFIX_DIR` must point to the repo root. Set it before building:
    ```bash
    export IDEFIX_DIR=$(pwd)  # or absolute path
    ```
- **Build location**: Always build from an example/test directory, not the repo root:
   ```bash
   cd test/HD/sod
   cmake $IDEFIX_DIR [-DOPTION=...]
   make -j8
   ```
- **CMake options**: Use `cmake $IDEFIX_DIR -LH` to list all options. Key ones: `-DIdefix_MPI=ON`, `-DKokkos_ENABLE_OPENMP=ON`, `-DIdefix_RECONSTRUCTION=Parabolic`, `-DIdefix_DEBUG=ON` (slow).
- **MPI runs**: Domain decomposition (`-dec`) is mandatory unless all of `NX`, `NY`, `NZ`, and `nproc` are powers of 2. Example: `mpirun -np 4 ./idefix -dec 2 2`.
- **GPU MPI**: Add `--kokkos-num-devices=N` to specify GPUs per node: `mpirun -np 8 ./idefix -dec 1 2 4 --kokkos-num-devices=4`.
- **Profiling**: Add `-profile` flag at runtime (no recompile needed): `./idefix -profile`.

## Testing

- **Python environment**: Always use the Python environment in `test/env`:
  ```bash
   source $IDEFIX_DIR/test/env/bin/activate
   ```
- **Reference files**: Required for validation. Ensure `reference/` submodule is cloned: `git clone --recurse-submodules`.
- **Test dependencies**: `pip install -r test/python_requirements.txt` (numpy, matplotlib, scipy, pytest, jsonschema, etc.).
- **Test runner**: Always use `python test.py` from the repo root. To test a specific directory, use the `-subdir` option:
   ```bash
   python test.py -subdir test/HD/sod
   ```
- **Run a single test**: From a test directory, use `testme.py` (deprecated!):
  ```bash
   cd $IDEFIX_DIR/test/HD/sod
   ./testme.py -all  # runs all algorithm combinations
   ```
- **Test configuration**: Tests are defined via `testme.json` files (validated against `pytools/testme.schema.json`).
- **Full test suite**: Run `python test.py` from repo root, or use pytest directly.
- **CI test order**: lint → base_checks (HD/MHD shocks, parabolic) → advanced_checks (Fargo, ShearingBox, SelfGravity, Planet, Dust, Utils) → documentation.

## Code Structure

- **Source**: `src/` contains core C++20 code (Kokkos-based, C++20 required).
- **Tests**: `test/` contains test cases organized by physics (HD, MHD, SelfGravity, Planet, Dust, utils).
- **Python tools**: `pytools/` contains test infrastructure (`idfx_test.py`, `idfx_test_run.py`, `idfx_test_gen.py`).
- **Kokkos submodule**: `src/kokkos/` is a Kokkos fork (excluded from pre-commit hooks).
- **Kokkos features**: When adding new features, always try to use existing functions before implementing something new. When dealing with Kokkos features (Views, loops, etc.), always start by looking in the Kokkos codebase (`src/kokkos`) before trying to implement anything yourself.
- **Entry point**: `src/main.cpp` → `src/idefix.hpp` → problem-specific `setup.cpp`.

## Development Workflow

- **Pre-commit hooks**: Auto-format (ruff, inifix) and lint (cpplint, zizmor). Install with:
  ```bash
python3 -m pip install pre-commit
pre-commit install
```
  **Note**: `cpplint` does NOT auto-fix — must be addressed manually.
- **Code style**: Google C++ style guide (enforced by cpplint). Excludes `src/kokkos/`.
- **Python formatting**: ruff (py310 target) with select rules: F (pyflakes), B (bugbear), I (isort), NPY (numpy).
- **Werror**: Enable with `-DIdefix_WERROR=ON` to treat compiler warnings as errors.
- **Debug builds**: `-DIdefix_DEBUG=ON` adds memory checks and verbose output (significantly slower).

## Gotchas

- **Kokkos GPU requirements**: If using CUDA, Kokkos requires `-DKokkos_ENABLE_CUDA_LAMBDA=ON` (forced automatically by Idefix CMake).
- **MPI + HDF5**: Parallel HDF5 is required when both `-DIdefix_MPI=ON` and `-DIdefix_HDF5=ON` are set.
- **Loop patterns**: Some patterns are incompatible with certain backends (e.g., SIMD loop pattern conflicts with OpenMP, CUDA, HIP).
- **Precision**: Single precision via `-DIdefix_PRECISION=Single` adds `SINGLE_PRECISION` define.
- **Restart files**: Some files should not be overwritten during restart runs (checked in tests).
- **Reference repo**: The `idefix-code/reference` repository is a separate submodule containing large reference files for non-regression tests.

## File Types

- `testme.json`: Test configuration (validated by schema). Defines variants, defaults, and when clauses.
- `testme.py`: Python test script per test directory. Uses `pytools.idfx_test` module.
- `idefix.ini`: Simulation parameter files (multiple per test for different algorithms).
- `definitions.hpp`: Problem-specific definitions (default, can be overridden via `-DIdefix_DEFS=...`).

## Quick Commands

| Task | Command |
|------|---------|
| Clone with submodules | `git clone --recurse-submodules https://github.com/idefix-code/idefix.git` |
| Install test deps | `pip install -r test/python_requirements.txt` |
| Run all tests | `python test.py` (from repo root) |
| Run single test dir | `cd test/HD/sod && ./testme.py -all` |
| Validate testme.json files | `python test.py --validate-testme-jsons` |
| Build example | `cd test/HD/sod && cmake $IDEFIX_DIR && make -j8` |
| Run with MPI | `mpirun -np 4 ./idefix -dec 2 2` |
| Run with GPU MPI | `mpirun -np 8 ./idefix -dec 1 2 4 --kokkos-num-devices=4` |
