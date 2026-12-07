# PhD Programs

General program dump and scratch book for the PhD repository.

## Python environment

Run `./scripts/venv-install-script.sh` to recreate `.venv` and install the
requirements. It uses Python 3.11 or 3.12 on `PATH`, or tries common HPC
Python modules. If neither is available, install a compatible Python with
`venv`, `ensurepip`, and `ctypes` support or load the appropriate module
before running the script. It does not install a system Python.

The script clears the existing `.venv`: stop jobs using it first. It installs
the `.venv` Jupyter kernel for the current user. If a Python module is needed
for the interpreter or its shared libraries, load it in future job shells too.
Git, network access, and any native dependencies needed by packages without
compatible binary wheels are also required.

21cmSense is limited to version 2 because version 3 requires NumPy 2.
21cmFAST 4 also requires NumPy 2 and native libraries; OSKAR requires a
separate native installation. These are not installed by the default
requirements.
