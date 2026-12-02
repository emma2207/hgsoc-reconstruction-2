#!/bin/bash
# Create all conda environments described by conda_env_versions/*-installed.yml.
#
# Usage: ./create_conda_envs.sh [-f] <env_dir>
#   <env_dir>  directory in which the environments are created (must match
#              params.conda in nextflow.config)
#   -f         remove and recreate environments that already exist
#
# Environments are created at <env_dir>/<name>, where <name> is the `name:`
# field of each yml file, as referenced by "${params.conda}/<name>" in the
# Nextflow modules.

set -euo pipefail

# Check for -f flag
FORCE=0
if [[ "${1:-}" == "-f" ]]; then
    FORCE=1
    shift
fi

# Check for exactly one argument
if [[ $# -ne 1 ]]; then
    echo "Usage: $0 [-f] <env_dir>" >&2
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="${SCRIPT_DIR}/nextflow.config"
YML_DIR="${SCRIPT_DIR}/conda_env_versions"

mkdir -p "$1"
ENV_DIR="$(cd "$1" && pwd -P)"

# Resolve params.conda from nextflow.config, expanding ${USER}
CONFIG_LINE="$(grep -E '^[[:space:]]*params\.conda[[:space:]]*=' "$CONFIG" | head -n 1 || true)"
if [[ -z "$CONFIG_LINE" ]]; then
    echo "ERROR: could not find params.conda in $CONFIG" >&2
    exit 1
fi
CONFIG_CONDA="$(sed -E 's/^[^=]*=[[:space:]]*["'"'"']([^"'"'"']*)["'"'"'].*$/\1/' <<< "$CONFIG_LINE")"
CONFIG_CONDA="${CONFIG_CONDA//\$\{USER\}/${USER}}"
CONFIG_CONDA="${CONFIG_CONDA//\$USER/${USER}}"
CONFIG_CONDA="${CONFIG_CONDA%/}"

if [[ "$CONFIG_CONDA" == *'$'* ]]; then
    echo "ERROR: params.conda ('$CONFIG_CONDA') contains unresolved variables." >&2
    exit 1
fi

CONFIG_REAL="$CONFIG_CONDA"
[[ -d "$CONFIG_CONDA" ]] && CONFIG_REAL="$(cd "$CONFIG_CONDA" && pwd -P)"

if [[ "$ENV_DIR" != "$CONFIG_REAL" ]]; then
    echo "ERROR: environment directory does not match nextflow.config." >&2
    echo "  provided:        $ENV_DIR" >&2
    echo "  params.conda:    $CONFIG_CONDA" >&2
    echo "Update params.conda in $CONFIG or provide the matching directory." >&2
    exit 1
fi

# Load conda on HPC if it is not already available
if ! command -v conda >/dev/null 2>&1; then
    if command -v module >/dev/null 2>&1 || [[ -f /etc/profile.d/modules.sh ]]; then
        command -v module >/dev/null 2>&1 || source /etc/profile.d/modules.sh
        module load miniforge
    fi
fi
if ! command -v conda >/dev/null 2>&1; then
    echo "ERROR: conda not found (tried 'module load miniforge')." >&2
    exit 1
fi

shopt -s nullglob
ymls=("$YML_DIR"/*.yml)
if [[ ${#ymls[@]} -eq 0 ]]; then
    echo "ERROR: no .yml files found in $YML_DIR" >&2
    exit 1
fi

# Create each environment
failed=()
for yml in "${ymls[@]}"; do
    name="$(grep -m1 -E '^name:' "$yml" | sed -E 's/^name:[[:space:]]*//; s/[[:space:]]+$//')"
    if [[ -z "$name" ]]; then
        echo "WARNING: no name in $yml, skipping" >&2
        failed+=("$(basename "$yml")")
        continue
    fi
    prefix="${ENV_DIR}/${name}"

    if [[ -d "$prefix" ]]; then
        if [[ $FORCE -eq 1 ]]; then
            echo "Removing existing environment $prefix"
            conda env remove -y -p "$prefix"
        else
            echo "Skipping $name: $prefix already exists (use -f to recreate)"
            continue
        fi
    fi

    echo "Creating $name from $(basename "$yml") -> $prefix"
    # -p overrides the 'prefix:' line recorded in the yml
    if ! conda env create -y -p "$prefix" -f "$yml"; then
        echo "FAILED: $name" >&2
        failed+=("$name")
    fi
done

if [[ ${#failed[@]} -gt 0 ]]; then
    echo "Failed environments: ${failed[*]}" >&2
    exit 1
fi
echo "All environments are in place under $ENV_DIR"
