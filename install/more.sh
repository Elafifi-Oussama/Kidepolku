#!/usr/bin/env bash
# Add further engines to a Kidepolku folder made by linux.sh. No administrator rights.
#
#   bash more.sh FOLDER NAME...     ambertools psi4 nwchem cp2k espresso dftbplus, or all
#
# Each engine gets a folder of its own below FOLDER/more, because they need libraries that
# do not fit together. Delete that folder and its links in FOLDER/bin to remove one.
set -euo pipefail

stop() {
    echo "Stopped. $1" >&2
    exit 1
}

known=(ambertools psi4 nwchem cp2k espresso dftbplus)
(($# >= 2)) || stop "Write the folder and one or more of: ${known[*]} all"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
target=$1
shift
[[ $target == /* ]] || target=$PWD/$target
[[ -x $target/bin/kidepolku && -f $target/activate.sh ]] || stop "$target was not made by linux.sh."
names=("$@")
[[ $1 != all ]] || names=("${known[@]}")
for name in "${names[@]}"; do
    [[ -f $here/more/$name.lock ]] || stop "$name is unknown. Choose from: ${known[*]} all"
    [[ ! -e $target/more/$name ]] || stop "$target/more/$name already exists. Delete it first."
done

tool=
for name in micromamba mamba conda; do
    if tool=$(command -v "$name"); then break; fi
done
[[ -n $tool ]] || stop "Install micromamba first. See https://mamba.readthedocs.io"

# A program that needs settings gets a small start file. The others are linked.
start() {
    local program=$1 settings=$2
    printf '#!/bin/bash\n%s\nexec "%s" "$@"\n' "$settings" "$root/bin/$program" \
        >"$target/bin/$program"
    chmod +x "$target/bin/$program"
}
link() {
    ln -s "$root/bin/$1" "$target/bin/${2:-$1}"
}

for name in "${names[@]}"; do
    root=$target/more/$name
    echo "Installing $name into $root"
    "$tool" create --yes --prefix "$root" --file "$here/more/$name.lock"
    case $name in
    ambertools)
        for program in antechamber sqm parmchk2 tleap cpptraj; do
            start "$program" "export AMBERHOME=\"$root\" PATH=\"$root/bin:\$PATH\""
        done
        ;;
    psi4)
        start psi4 "unset PYTHONPATH VIRTUAL_ENV
export PATH=\"$root/bin:\$PATH\" PSIDATADIR=\"$root/share/psi4\""
        ;;
    nwchem) link nwchem ;;
    cp2k)
        link cp2k.psmp cp2k
        echo "export CP2K_DATA_DIR=\"$root/share/cp2k/data\"" >>"$target/activate.sh"
        ;;
    espresso)
        for program in "$root"/bin/*.x; do link "$(basename "$program")"; done
        ;;
    dftbplus) link dftb+ ;;
    esac
done

echo
# shellcheck disable=SC1091
source "$target/activate.sh"
kidepolku doctor --test
echo
kidepolku tools
cat <<EOF

DFTB+ needs a parameter set and Quantum ESPRESSO needs pseudopotentials. Their licences
ask you to download them yourself. kidepolku doctor names the two settings.
EOF
