# PhD Programs

General program dump and scratch book for the PhD repository.

## Python environment

Run `./scripts/venv-install-script.sh [1|2|3]` to recreate `.venv`:

1. Basic (default): NumPy 1 and 21cmSense 2.
2. 21cmFAST: NumPy 2, 21cmSense 3 and 21cmFAST 4.
3. OSKAR Python bindings: the basic requirements plus `oskarpy`.

The script prompts for a choice when run interactively without an argument;
press Enter for basic. Without an argument in a non-interactive shell it uses
basic. The requirement files are in [`environments/`](environments/).
Each selection replaces the same `.venv`, rather than creating three
environments. The basic and 21cmFAST files repeat their common dependencies
because their NumPy and 21cmSense constraints differ; keep those common
dependencies in sync when updating them.

The installer uses Python 3.11 or 3.12 on `PATH`, or tries common HPC
Python modules. If neither is available, install a compatible Python with
`venv`, `ensurepip`, and `ctypes` support or load the appropriate module
before running the script. It does not install a system Python.

The script clears the existing `.venv`: stop jobs using it first. It installs
the `.venv` Jupyter kernel for the current user. If a Python module is needed
for the interpreter or its shared libraries, load it in future job shells too.
Git, network access, and any native dependencies needed by packages without
compatible binary wheels are also required.

21cmFAST requires a C compiler, GSL and float-enabled FFTW; see the
[21cmFAST installation guide](https://21cmfast.readthedocs.io/en/v4.1.0/installation.html).
The OSKAR profile requires native OSKAR headers and libraries and C/C++
compilers; see the [OSKAR Python installation guide](https://ska-telescope.gitlab.io/sim/oskar/python/quickstart.html).
It installs the basic requirements first and builds the bindings without build
isolation so they use the environment's NumPy headers.
Neither profile installs these native prerequisites. The 21cmFAST profile's
NumPy 2 compatibility with project workflows has not been verified.
