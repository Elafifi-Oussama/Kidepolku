#!/usr/bin/env bash
# Install Kidepolku and seven engines for one user on 64-bit Linux. No administrator rights.
#
#   bash linux.sh [FOLDER]        The default folder is $HOME/kidepolku
#
# Everything goes into that folder. Delete the folder to remove it.
set -euo pipefail

stop() {
    echo "Stopped. $1" >&2
    exit 1
}

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
target=${1:-$HOME/kidepolku}
[[ $target == /* ]] || target=$PWD/$target

[[ $(uname -s)-$(uname -m) == Linux-x86_64 ]] || stop "This installer needs 64-bit x86 Linux."
grep -qw avx2 /proc/cpuinfo || stop "This processor has no AVX2. Install from environment.yml instead."
[[ ! -e $target ]] || stop "$target already exists. Choose another folder or delete it first."

tool=
for name in micromamba mamba conda; do
    if tool=$(command -v "$name"); then break; fi
done
[[ -n $tool ]] || stop "Install micromamba first. See https://mamba.readthedocs.io"

# A release has the wheel beside this script. A checkout is installed from its source.
shopt -s nullglob
wheels=("$here"/kidepolku-*.whl "$here"/../kidepolku-*.whl)
if ((${#wheels[@]} == 1)); then
    package=${wheels[0]}
elif ((${#wheels[@]} == 0)) && [[ -f $here/../pyproject.toml ]]; then
    package=$here/..
else
    stop "Keep exactly one Kidepolku wheel beside this script."
fi

echo "Installing into $target. This downloads about 800 MB and needs 3.5 GB."
"$tool" create --yes --prefix "$target" --file "$here/linux-64.lock"
python=$target/bin/python
export PYTHONNOUSERSITE=1
"$python" -m pip install --no-deps --require-hashes --only-binary :all: -r "$here/requirements.txt"
"$python" -m pip install --no-deps "$package"

# Engines find their data through PATH alone, so no shell profile is changed.
cat >"$target/activate.sh" <<EOF
export PATH="$target/bin:\$PATH"
export PYTHONNOUSERSITE=1
EOF

echo
PATH=$target/bin:$PATH "$target/bin/kidepolku" doctor --test
cat <<EOF

Installed. Start each session with:

    source $target/activate.sh
    kidepolku new fluid argon.study
    kidepolku run argon.study

Add AmberTools, Psi4, NWChem, CP2K, Quantum ESPRESSO and DFTB+ when you need them:

    bash $here/more.sh $target all

EOF
