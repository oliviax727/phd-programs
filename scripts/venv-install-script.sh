#!/bin/bash

main() (
    set -euo pipefail

    local root python="" candidate module_name selection requirements
    root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
    cd "$root"

    if (( $# > 1 )); then
        echo "Usage: ${BASH_SOURCE[0]} [1|2|3]" >&2
        return 1
    fi
    selection="${1:-}"
    if (( $# == 0 )) && [[ -t 0 ]]; then
        echo "Select environment: 1) basic  2) 21cmFAST  3) oskarpy"
        if ! read -r -p "Choice [1]: " selection; then
            echo "Error: no selection received." >&2
            return 1
        fi
    fi
    if (( $# == 0 )) && [[ -z "$selection" ]]; then
        selection=1
    fi
    case "$selection" in
        1) requirements="$root/environments/requirements-basic.txt" ;;
        2) requirements="$root/environments/requirements-21cmfast.txt" ;;
        3) requirements="$root/environments/requirements-oskarpy.txt" ;;
        *)
            echo "Error: choose 1 (basic), 2 (21cmFAST), or 3 (oskarpy)." >&2
            return 1
            ;;
    esac
    if [[ ! -f "$requirements" ]]; then
        echo "Error: requirements file not found: $requirements" >&2
        return 1
    fi

    select_python() {
        local executable base
        executable="$(command -v "$1")" || return 1
        base="$("$executable" -c 'import os, sys; print(os.path.abspath(sys._base_executable))' 2>/dev/null)" || return 1
        "$base" -c 'import sys, ctypes, ensurepip, venv; sys.exit(sys.version_info[:2] not in ((3, 11), (3, 12)))' 2>/dev/null || return 1
        python="$base"
    }

    if ! select_python python3; then
        for candidate in python3.12 python3.11; do
            if select_python "$candidate"; then
                break
            fi
        done
    fi

    if [[ -z "$python" ]] && command -v module >/dev/null 2>&1; then
        for module_name in python/3.11 python/3.12 cray-python/3.11 cray-python/3.12; do
            echo "Trying module $module_name..."
            if module load "$module_name" && select_python python3; then
                echo "Using module $module_name; load it in future shells if your Python requires it."
                break
            fi
        done
    fi

    if [[ -z "$python" ]]; then
        echo "Error: Python 3.11 or 3.12 with ctypes, venv and ensurepip is required." >&2
        echo "Install a compatible Python and its venv support, or load a compatible module, then retry." >&2
        return 1
    fi

    echo "Using $python ($("$python" --version)) with $requirements"
    echo "Recreating $root/.venv; do not run this while jobs are using it."
    "$python" -m venv --clear "$root/.venv"
    "$root/.venv/bin/python" -m pip install --upgrade pip
    if [[ "$selection" == 3 ]]; then
        "$root/.venv/bin/python" -m pip install -r "$root/environments/requirements-basic.txt" setuptools wheel
        "$root/.venv/bin/python" -m pip install --no-build-isolation -r "$requirements"
    else
        "$root/.venv/bin/python" -m pip install -r "$requirements"
    fi
    "$root/.venv/bin/python" -m pip check
    "$root/.venv/bin/python" -m ipykernel install --user --name=.venv
)

main "$@"
installer_status=$?
if (( installer_status != 0 )); then
    if [[ "${BASH_SOURCE[0]}" != "$0" ]]; then
        return "$installer_status"
    fi
    exit "$installer_status"
fi
unset installer_status

if [[ "${BASH_SOURCE[0]}" != "$0" ]]; then
    # shellcheck disable=SC1091
    source "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)/.venv/bin/activate"
fi

# cmake -DCMAKE_INSTALL_PREFIX=/scratch/mwaeor/ohrw/oskareor.data/ -DFIND_OPENCL=ON -DOpenCL_INCLUDE_DIR=/software/setonix/rocm/rocm-6.4.1/include/ -DOpenCL_LIBRARY=/usr/lib64/libOpenCL.so ../

# python3.12 -m venv .venv-21cmfast
# .venv-21cmfast/bin/python -m pip install --upgrade pip
# .venv-21cmfast/bin/python -m pip install '21cmFAST>=4,<5'
# .venv-21cmfast/bin/python -c 'import py21cmfast; print(py21cmfast.__version__)'