# Install Kidepolku

| Computer | Use | Engines included |
| --- | --- | --- |
| Linux | `install/linux.sh` | LAMMPS, GROMACS, OpenMM, xTB, MOPAC, TBLite, PySCF |
| CSC Roihu | Tykky with `install/environment.yml` | the same seven |
| Windows 10 or 11, 64-bit | the setup program | LAMMPS, OpenMM, xTB, MOPAC, TBLite, PySCF |
| Any, with Python 3.11+ | `python -m pip install .` | none. Add extras or your own engines |

After every installation run

```bash
kidepolku doctor --test
```

It runs two argon atoms on LAMMPS, OpenMM and GROMACS and compares the energy
with the exact value. `WORKS` is the answer you want. The command returns 1 if
an engine is `BROKEN` or `WRONG`.

## Linux

You need 64-bit x86, a processor with AVX2, 3.5 GB of disk space and
[micromamba](https://mamba.readthedocs.io), mamba or conda. No administrator.

```bash
bash install/linux.sh $HOME/kidepolku
source $HOME/kidepolku/activate.sh
```

Every package is fixed by address and hash in `linux-64.lock` and
`requirements.txt`. Nothing outside the chosen folder is changed. Delete the
folder to remove Kidepolku.

AmberTools, Psi4, NWChem, CP2K, Quantum ESPRESSO and DFTB+ need other package
versions. One more command adds all or some of them, each in its own folder:

```bash
bash install/more.sh $HOME/kidepolku all
bash install/more.sh $HOME/kidepolku ambertools nwchem
```

All six download about 2.3 GB and need 7.5 GB. AmberTools provides AM1-BCC charges.
DFTB+ also needs a parameter set and Quantum ESPRESSO needs pseudopotentials,
which you download yourself. `kidepolku doctor` names the settings.
`KIDEPOLKU_LMP` and `KIDEPOLKU_GMX` select a special LAMMPS or GROMACS build,
for example one compiled for your cluster. `gmx_mpi` works for a fluid.

## CSC Roihu

CSC asks users to install conda packages with
[Tykky](https://docs.csc.fi/supercomputing/containers/tykky/). Copy the
`install` folder and the Kidepolku wheel to `/projappl/<project>/`, then

```bash
module purge
module load tykky
mkdir kidepolku
conda-containerize new --mamba -r install/requirements.txt --prefix kidepolku install/environment.yml
echo "pip install --no-deps $PWD/kidepolku-*.whl" > add.sh
conda-containerize update kidepolku --post-install add.sh
export PATH="$PWD/kidepolku/bin:$PATH"
```

These commands follow the CSC guide. They have **not been run on Roihu**.
Run `kidepolku doctor --test` on a compute node as well, because login and
compute nodes can differ.

## Windows

1. Open `Kidepolku-Setup.exe`. Windows shows a warning, because the program is
   not signed. Compare its SHA-256 with `SHA256SUMS` first:
   `Get-FileHash Kidepolku-Setup.exe` in PowerShell.
2. Choose a folder and select **Install**. No administrator is needed.
3. Open **Kidepolku Studio** from the Start menu. Your browser opens.
   Keep the small window open while you work.

**Kidepolku Terminal** gives you the `kidepolku` command. Results go to
`Kidepolku` in your user folder. Uninstall from Windows Settings. Your results
stay.

GROMACS has no supported Windows build. Use Linux, WSL or a cluster for it.
A study file saved in Studio runs there unchanged.

If your user name has letters such as ä or ع and OpenMM reports that it has no
CPU platform, install into `C:\Kidepolku`.

The setup contains LAMMPS (GPL-2.0) and xTB and TBLite (LGPL-3.0) as separate
programs. The `licenses` folder holds every licence. `PACKAGES.txt` lists each
source address and hash.

### Build the setup program again

```bash
export SOURCE_DATE_EPOCH=1798156800   # 25 December 2026, the date of 0.3.0rc1
python -m build --wheel
python developer/windows/build.py dist/kidepolku-*.whl Kidepolku-Setup.exe --cache cache --stage stage
```

This runs on Linux with `makensis` 3.09. The same source gives the same setup
program, byte for byte. The wheel has the same content each time, but its
compressed bytes also depend on the zlib library of the Python that builds it.
