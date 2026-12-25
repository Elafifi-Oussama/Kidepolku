"""Files from other people: nothing in a shared run folder may start a program."""

import os
import re
import socket
import threading
from importlib.util import find_spec
from pathlib import Path

import pytest

from kidepolku import Study, StudyError
from kidepolku._engine import read_openmm
from kidepolku.studio._server import Studio

mm = pytest.importorskip("openmm")
SOURCE = Path(str(find_spec("kidepolku").origin)).parent  # type: ignore[union-attr]


class Boom:
    """OpenMM stores a Python function as a pickle, and reading a pickle runs code."""

    def __init__(self, mark: Path) -> None:
        self.mark = str(mark)

    def __call__(self, state: object) -> tuple[float, None]:
        return 0.0, None

    def __reduce__(self) -> tuple[object, tuple[str, int]]:
        return os.mkdir, (self.mark, 0o700)


def hostile(mark: Path) -> dict[str, str]:
    force = mm.PythonForce(Boom(mark))
    system = mm.System()
    system.addParticle(1.0)
    system.addForce(force)
    plain = mm.XmlSerializer.serialize(system)
    outer = mm.CustomCVForce("a")
    outer.addCollectiveVariable("a", mm.PythonForce(Boom(mark)))
    nested = mm.System()
    nested.addParticle(1.0)
    nested.addForce(outer)
    return {
        "plain": plain,
        "entity": plain.replace('type="PythonForce"', 'type="&#80;ythonForce"'),
        "quotes": plain.replace('type="PythonForce"', "type='PythonForce'"),
        "nested": mm.XmlSerializer.serialize(nested),
        "root": mm.XmlSerializer.serialize(mm.PythonForce(Boom(mark))),
    }


@pytest.mark.skipif(not hasattr(mm, "PythonForce"), reason="OpenMM without PythonForce")
@pytest.mark.parametrize("name", ["plain", "entity", "quotes", "nested", "root"])
def test_stored_python_code_never_runs(name: str, tmp_path: Path) -> None:
    mark = tmp_path / "ran"
    text = hostile(mark)[name]
    with pytest.raises(ValueError, match="does not write"):
        read_openmm(text)
    assert not mark.exists()
    # The same text does run code when OpenMM reads it alone, so the check matters.
    mm.XmlSerializer.deserialize(text)
    assert mark.exists()


def test_ordinary_objects_are_unchanged() -> None:
    system = mm.System()
    for _ in range(3):
        system.addParticle(1.2345678901234567)
    bond = mm.HarmonicBondForce()
    bond.addBond(0, 1, 0.1, 1e5 / 3)
    outside = mm.CustomExternalForce("k*x^2")
    outside.addGlobalParameter("k", 0.1)
    system.addForce(bond)
    system.addForce(outside)
    integrator = mm.CustomIntegrator(0.001)
    integrator.addComputePerDof("v", "v+dt*f/m")
    for item in (system, integrator):
        text = mm.XmlSerializer.serialize(item)
        assert mm.XmlSerializer.serialize(read_openmm(text)) == text


def test_broken_xml_is_explained() -> None:
    with pytest.raises(ValueError, match="not a complete OpenMM file"):
        read_openmm("<System")


def test_every_reader_uses_the_checked_route() -> None:
    direct = {
        p.name
        for p in SOURCE.rglob("*.py")
        if re.search(r"XmlSerializer\s*\.\s*deserialize", p.read_text(encoding="utf-8"))
    }
    assert direct == {"_engine.py"}


@pytest.mark.parametrize(
    "path", [r"\\\\host\share\a.xyz", "//host/share/a.xyz", r"\\/host\a.xyz"]
)
def test_network_paths_are_refused(path: str, tmp_path: Path) -> None:
    text = f"study: energy\nmolecule: {path}\nmethod: RHF\nbasis: STO-3G\n"
    with pytest.raises(StudyError, match="Network paths"):
        Study.parse(text, tmp_path)


def test_silent_connection_is_closed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    server = Studio(tmp_path, None, True)
    monkeypatch.setattr(server.RequestHandlerClass, "timeout", 0.3)
    thread = threading.Thread(target=server.serve_forever)
    thread.start()
    try:
        with socket.create_connection(("127.0.0.1", server.server_port), 5) as link:
            link.sendall(b"GET / HTTP/1.1\r\n")
            assert link.recv(100) == b""
    finally:
        server.shutdown()
        thread.join()
        server.server_close()
