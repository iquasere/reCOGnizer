#!/usr/bin/env bash
set -euo pipefail

# Discover the base environment instead of assuming its location.
PREFIX="$(conda info --base)"
dir="${PREFIX}/share/reCOGnizer"

mkdir -p "${dir}" "${PREFIX}/bin"

cp -r reCOGnizer/recognizer.py reCOGnizer/resources/* reCOGnizer/recognizer_lib/ "${dir}"

chmod +x "${dir}/recognizer.py"

# -f allows the installation script to replace an existing link.
ln -sf "${dir}/recognizer.py" "${PREFIX}/bin/recognizer"

# Fail during installation if the installed command cannot execute.
recognizer --version