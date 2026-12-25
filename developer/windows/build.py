"""Build the Windows setup program on Linux, from pinned files only.

    python developer/windows/build.py WHEEL OUTPUT.exe --cache DIR --stage DIR

Needs makensis 3.09 (package nsis) and Python 3.14, or an older Python with zstandard.
The same wheel gives the same bytes. See docs/INSTALL.md.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
import shutil
import subprocess
import tarfile
import urllib.request
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

try:
    from compression.zstd import decompress
except ImportError:
    import zstandard

    def decompress(raw: bytes) -> bytes:
        """Unpack one zstd frame with the older module."""
        return zstandard.ZstdDecompressor().decompressobj().decompress(raw)


HERE = Path(__file__).parent
SITE = "Lib/site-packages"
# Folders that no route in Kidepolku reads. Licences are copied before this step.
UNUSED = (
    "Library/include", "Library/lib", "Library/mingw-w64", "Library/share/doc",
    "Library/share/man", "Library/etc", "conda-meta", "etc", "include", "libs", "Tools",
    "Lib/test", "Lib/idlelib", "Lib/ensurepip", "Lib/tkinter", "Lib/turtledemo",
    f"{SITE}/OpenMM.libs/include", f"{SITE}/lammps/share", f"{SITE}/lammps/include", f"{SITE}/lammps/examples",
)  # fmt: skip
UNUSED_FILES = (
    "*.lib", "mkl_scalapack*", "mkl_blacs*", "mkl_cdft*", "mkl_pgi*",
    "mpiexec.exe", "msmpiLaunchSvc.exe", "smpd.exe", "phana.exe", "msi2lmp.exe",
)  # fmt: skip


def fetch(url: str, digest: str, cache: Path) -> bytes:
    """Return a pinned file from the cache or the network. Refuse any other content."""
    path = cache / f"{digest[:16]}-{url.rsplit('/', 1)[1]}"
    if not path.is_file():
        part = path.with_name(f"{path.name}.{os.getpid()}")
        with urllib.request.urlopen(url, timeout=120) as response:
            part.write_bytes(response.read())
        part.replace(path)  # Two builds may share this folder.
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != digest:
        path.unlink()
        raise SystemExit(f"SHA-256 mismatch for {url}")
    return raw


def put(stage: Path, name: str, raw: bytes) -> None:
    """Write one file below the stage folder, never outside it."""
    if PurePosixPath(name).is_absolute() or ".." in PurePosixPath(name).parts:
        raise SystemExit(f"Unsafe path {name}")
    path = stage / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(raw)


def unpack_conda(raw: bytes, runtime: Path, licences: Path, name: str) -> None:
    """Place a conda-forge package as its own installer would on Windows."""
    with ZipFile(io.BytesIO(raw)) as outer:
        parts = {n.split("-", 1)[0]: n for n in outer.namelist() if n.endswith(".zst")}
        info = tarfile.open(fileobj=io.BytesIO(decompress(outer.read(parts["info"]))))
        files = tarfile.open(fileobj=io.BytesIO(decompress(outer.read(parts["pkg"]))))
    index = json.loads(info.extractfile("info/index.json").read())  # type: ignore[union-attr]
    python = index.get("noarch") == "python"
    for member in info:
        if member.isfile() and member.name.startswith("info/licenses/"):
            target = f"{name}/{member.name.removeprefix('info/licenses/')}"
            put(licences, target, info.extractfile(member).read())  # type: ignore[union-attr]
    for member in files:
        if member.isdir():
            continue
        if not member.isfile():
            raise SystemExit(f"{name} holds a link: {member.name}")
        path = member.name
        if python and path.startswith("site-packages/"):
            path = f"Lib/{path}"
        elif python and path.startswith("python-scripts/"):
            path = f"Scripts/{path.split('/', 1)[1]}"
        put(runtime, path, files.extractfile(member).read())  # type: ignore[union-attr]


def unpack_wheel(raw: bytes, runtime: Path, licences: Path, name: str) -> None:
    """Place a wheel in site-packages."""
    with ZipFile(io.BytesIO(raw)) as archive:
        for item in sorted(archive.namelist()):
            if item.endswith("/"):
                continue
            path = f"{SITE}/{item}"
            top, _, rest = item.partition("/")
            if top.endswith(".data"):
                kind, _, rest = rest.partition("/")
                folder = {"purelib": SITE, "platlib": SITE, "scripts": "Scripts"}
                path = f"{folder.get(kind, '.')}/{rest}"
            content = archive.read(item)
            put(runtime, path, content)
            lower = item.lower()
            if ".dist-info/" in lower and (
                "licen" in lower or "copying" in lower or lower.endswith("/metadata")
            ):
                put(licences, f"{name}/{item.split('.dist-info/', 1)[1]}", content)


def prune(runtime: Path) -> None:
    """Remove development files and test suites."""
    for name in UNUSED:
        shutil.rmtree(runtime / name, ignore_errors=True)
    for pattern in UNUSED_FILES:
        for path in runtime.rglob(pattern):
            path.unlink()
    for path in runtime.rglob("*.pdb"):
        # Debug symbols and protein structures share this ending. Keep the structures.
        with path.open("rb") as stream:
            symbols = stream.read(16) == b"Microsoft C/C++ "
        if symbols:
            path.unlink()
    for package in ("numpy", "scipy", "pyscf", "h5py", "rdkit", "psutil", "lammps"):
        for name in ("tests", "test"):
            for folder in sorted((runtime / SITE / package).rglob(name)):
                shutil.rmtree(folder, ignore_errors=True)
    for folder in sorted(runtime.rglob("__pycache__")):
        shutil.rmtree(folder, ignore_errors=True)


def launchers(root: Path, version: str, lock: list[tuple[str, str]]) -> None:
    """Write the two start files, the search path and a list of contents."""

    def text(name: str, lines: str) -> None:
        put(root, name, lines.replace("\n", "\r\n").encode("ascii"))

    text(
        "runtime/kidepolku-env.cmd",
        "@rem Search path for one window. Nothing on this computer is changed.\n"
        '@set "KP=%~dp0"\n'
        '@set "PATH=%KP%;%KP%Library\\bin;%KP%Scripts;'
        '%KP%Lib\\site-packages\\lammps;%PATH%"\n'
        # OpenMM reads its plugin folder with the old character set. A short name has only
        # plain letters, also when the user name has others.
        '@for %%I in ("%KP%Lib\\site-packages\\OpenMM.libs\\lib\\plugins") do '
        '@set "OPENMM_PLUGIN_DIR=%%~sI"\n'
        '@set "PYTHONNOUSERSITE=1"\n@set "PYTHONUTF8=1"\n@set "PYTHONHOME="\n'
        '@set "PYTHONPATH="\n@set "KP="\n',
    )
    text("runtime/kidepolku.cmd", '@"%~dp0python.exe" -m kidepolku %*\n')
    text(
        "Kidepolku Studio.cmd",
        "@echo off\nsetlocal\ntitle Kidepolku Studio\n"
        'call "%~dp0runtime\\kidepolku-env.cmd"\ncd /d "%USERPROFILE%"\n'
        "echo Studio opens in your browser. Keep this window open while you work.\n"
        'python.exe -m kidepolku studio --open --output "%USERPROFILE%\\Kidepolku"\n'
        "if errorlevel 1 pause\n",
    )
    text(
        "Kidepolku Terminal.cmd",
        "@echo off\ntitle Kidepolku\n"
        'call "%~dp0runtime\\kidepolku-env.cmd"\n'
        'if not exist "%USERPROFILE%\\Kidepolku" mkdir "%USERPROFILE%\\Kidepolku"\n'
        'cd /d "%USERPROFILE%\\Kidepolku"\n'
        "echo Try: kidepolku doctor --test\n"
        "echo      kidepolku new fluid argon.study\n"
        "echo      kidepolku run argon.study\ncmd /k\n",
    )
    rows = "\n".join(f"{url}\n    sha256 {digest}" for url, digest in lock)
    text(
        "PACKAGES.txt",
        f"Kidepolku {version} for Windows contains these unchanged packages.\n"
        "Each licence is in the licenses folder. Source code: every conda-forge address\n"
        "names a feedstock at https://github.com/conda-forge with its source links. The\n"
        "LAMMPS wheel is built from https://github.com/lammps/lammps (GPL-2.0).\n\n"
        f"{rows}\n",
    )


def file_list(root: Path) -> str:
    """List every file in one fixed order, so the disk cannot change the result."""
    names = sorted(p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file())
    if len({n.casefold() for n in names}) != len(names):
        raise SystemExit("Two files differ only in case. Windows cannot hold both.")
    longest = max(names, key=len)
    if len(longest) > 180:
        raise SystemExit(f"Path too long for Windows: {longest}")
    lines, folder = [], None
    for name in sorted(names, key=lambda n: (PurePosixPath(n).parent.as_posix(), n)):
        parent = PurePosixPath(name).parent.as_posix()
        if parent != folder:
            folder = parent
            where = "" if parent == "." else "\\" + parent.replace("/", "\\")
            lines.append(f'SetOutPath "$INSTDIR{where}"')
        lines.append(f'File "{(root / name).as_posix().replace("$", "$$")}"')
    return "\n".join(lines) + "\n"


def main() -> None:
    """Download, unpack, prune and pack."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wheel", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--stage", type=Path, required=True)
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    root = args.stage.resolve() / "Kidepolku"
    root.mkdir(parents=True)
    runtime, licences = root / "runtime", root / "licenses"
    lock = []
    for line in (HERE / "win-64.lock").read_text().splitlines():
        if line.startswith("#") or not line:
            continue
        url, _, digest = line.partition("#")
        lock.append((url, digest))
        file = url.rsplit("/", 1)[1]
        raw = fetch(url, digest, args.cache)
        if file.endswith(".conda"):
            unpack_conda(raw, runtime, licences, file.rsplit("-", 2)[0])
        else:
            unpack_wheel(raw, runtime, licences, file.split("-", 1)[0])
    unpack_wheel(args.wheel.read_bytes(), runtime, licences, "kidepolku")
    version = args.wheel.name.split("-")[1]
    prune(runtime)
    launchers(root, version, lock)
    epoch = int(os.environ.get("SOURCE_DATE_EPOCH", "1767225600"))
    for path in root.rglob("*"):
        os.utime(path, (epoch, epoch))
    listing = args.stage / "files.nsh"
    listing.write_text(file_list(root))
    size = sum(p.stat().st_size for p in root.rglob("*") if p.is_file())
    subprocess.run(
        ["makensis", "-V2", "-NOCD", f"-DVERSION={version}", f"-DFILES={listing}",
         f"-DSIZE_KB={size // 1024}", f"-DOUTPUT={args.output.resolve()}",
         str(HERE / "setup.nsi")],
        check=True,
        env=dict(os.environ, SOURCE_DATE_EPOCH=str(epoch)),
    )  # fmt: skip
    digest = hashlib.sha256(args.output.read_bytes()).hexdigest()
    print(f"{digest}  {args.output.name}  {args.output.stat().st_size / 1e6:.0f} MB")
    print(f"{size / 1e6:.0f} MB after installation")


if __name__ == "__main__":
    main()
