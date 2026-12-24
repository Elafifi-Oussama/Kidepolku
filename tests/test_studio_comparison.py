"""Check the browser comparison against independent arithmetic and live water runs."""

import csv
import json
import math
import shutil
import subprocess
from pathlib import Path
from typing import Any

import pytest

import kidepolku.studio as studio
from kidepolku.studio._science import providers
from kidepolku.studio._server import Session

_JS = Path(studio.__file__).parent / "comparison.js"


def _run(script: str, data: object = None) -> Any:
    node = shutil.which("node")
    if not node:
        pytest.skip("Optional Node.js for browser calculation tests")
    out = subprocess.run(
        [
            node,
            "-e",
            "const {compare,csv} = require(process.argv[1]);\n"
            "const assert = require('node:assert/strict');\n"
            "const records = JSON.parse(require('node:fs').readFileSync(0,'utf8'));\n"
            + script,
            str(_JS),
        ],
        capture_output=True,
        text=True,
        input=json.dumps(data, allow_nan=False),
        timeout=20,
    )
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


# Synthetic water coordinates, forces and energies for testing arithmetic only.
_FIXTURE = """
function run(id, engine, energy, forces){
  const settings = {kind:"point", engine, method:"RHF",basis:"STO-3G"};
  const geometry = {symbols:["O","H","H"],points:[[0,0,0],[0,0,0.1],[0.1,0,0]],
                    bonds:[[1,2],[1,3]],sha256:"c".repeat(64)};
  const parameters = {method:"RHF",basis:"STO-3G",charge_number:0,multiplicity:1,
    coordinates_nm:geometry.symbols.map((s,i)=>[s,geometry.points[i]])};
  return {id:id.repeat(16),cid:null,settings,request:{settings,geometry,
    identity:{origin:"XYZ",file_sha256:"d".repeat(64)}},
    provenance:{engine,version:"test",parameters,converged:true,study_sha256:"e".repeat(64),
      energy_kJ_mol:energy,forces_kJ_mol_nm:structuredClone(forces),atom_maps:[1,2,3],
      force_convention:"negative total energy gradient in input atom order"},
    results:{energy,forces,energy_kind:"total_energy"}};
}
const a=run("a","PySCF",-10,[[1,2,3],[0,0,0],[-1,-2,-3]]);
const b=run("b","Psi4",-9.5,[[4,-2,3],[0,0,0],[-4,2,-3]]);
"""


def test_component_differences_and_csv_do_not_change_evidence() -> None:
    report, text = _run(
        _FIXTURE
        + """
      const before = JSON.stringify([a,b]);
      const r=compare(a,b), reverse=compare(b,a);
      assert.equal(JSON.stringify([a,b]),before);
      assert.equal(reverse.energy.difference,-0.5);
      assert.equal(reverse.rows[1].difference,4);
      assert.equal(reverse.rms_component,r.rms_component);
      delete a.results.energy_kind;
      assert.deepEqual(compare(a,b),r);
      console.log(JSON.stringify([r,csv(r)]));
    """
    )
    assert report["energy"]["difference"] == 0.5 and report["energy_unit"] == "kJ/mol"
    assert report["rms_component"] == pytest.approx(math.sqrt(50 / 9))
    assert report["largest_absolute"] == 4 and report["unit"] == "kJ/mol/nm"
    rows = list(csv.DictReader(text.splitlines()))
    assert len(rows) == 10 and rows[0]["unit"] == "kJ/mol"
    assert [float(row["b_minus_a"]) for row in rows] == [0.5, 3, -4, 0, 0, 0, 0, -3, 4, 0]
    assert all(r["run_a"] == "a" * 16 and r["run_b"] == "b" * 16 for r in rows)


@pytest.mark.parametrize(
    "change",
    [
        "b.id=a.id",
        "b.request.identity.file_sha256='0'.repeat(64)",
        "b.request.geometry.points[1][2]=0.2",
        "b.request.geometry.bonds.reverse()",
        "b.settings.kind='water'",
        "b.settings.kind='frequencies'",
        "b.settings.method='PM7'",
        "b.settings.basis=b.provenance.parameters.basis='6-31G'",
        "b.provenance.study_sha256='1'.repeat(64)",
        "b.provenance.parameters.charge_number=1",
        "b.provenance.parameters.multiplicity=3",
        "b.provenance.converged=false",
        "b.provenance.atom_maps.reverse()",
        "delete b.provenance.force_convention",
        "b.results.forces[0][0]=NaN",
        "b.results.energy_kind='heat_of_formation'",
        "b.provenance.energy_kJ_mol=1",
        "b.provenance.forces_kJ_mol_nm[0][2]=-3",
    ],
)
def test_point_refuses_incompatible_records(change: str) -> None:
    assert _run(_FIXTURE + change + ";assert.throws(()=>compare(a,b));console.log(true);")


def test_two_live_water_bases_through_checked_project(tmp_path: Path) -> None:
    pytest.importorskip("scipy")
    pytest.importorskip("pyscf")
    if providers()["PySCF"]["reason"] or not shutil.which("node"):
        pytest.skip("Optional PySCF and Node.js comparison profile unavailable")
    session = Session(tmp_path, None, True)
    project = session.dispatch("project-create", dict(name="Water spectra"))
    ids = []
    try:
        for basis in ["STO-3G", "6-31G"]:
            ticket = session.dispatch("review-water", dict(basis=basis))
            run = session.dispatch(
                "run", dict(ticket=ticket["ticket"], geometry=ticket["geometry"]["sha256"])
            )["id"]
            session.runs[run].result(timeout=180)
            project = session.dispatch(
                "project-link",
                dict(id=project["id"], revision=project["revision"], run=run),
            )
            ids.append(run)
        pair = [
            session.dispatch(
                "project-result",
                dict(id=project["id"], revision=project["revision"], run=run),
            )
            for run in ids
        ]
    finally:
        session.pool.shutdown()
    report, text = _run(
        """
       const [a,b]=records;
       const r=compare(a,b);
       assert.equal(compare(b,a).rows[0].difference,-r.rows[0].difference);
       for(const change of [
          c=>c.provenance.frequencies.masses_g_per_mol[1]=2,
          c=>c.provenance.frequencies.displacement_bohr*=2,
          c=>c.provenance.frequencies.rigid_modes=5,
          c=>c.provenance.frequencies.study_sha256=a.provenance.final_study_sha256,
          c=>c.results.warnings.push("check"),
          c=>c.results.imaginary.push(1),
          c=>c.results.wavenumbers[0]=c.provenance.frequencies.wavenumbers_cm_inverse[0]=-1,
          c=>c.results.wavenumbers[1]=0,
          c=>c.results.optimized.points.reverse(),
          c=>c.results.wavenumbers.pop(),
       ]){
          const c=structuredClone(b);
          change(c);
          assert.throws(()=>compare(a,c));
       }
       console.log(JSON.stringify([r,csv(r)]));
    """,
        pair,
    )
    assert report["unit"] == "cm⁻¹" and "energy" not in report
    assert report["a"]["id"] == ids[0] and report["b"]["id"] == ids[1]
    expected = [-433.038897, -151.505894, -245.637960]
    assert [r["difference"] for r in report["rows"]] == pytest.approx(expected, abs=0.01)
    assert report["largest_absolute"] == pytest.approx(abs(expected[0]), abs=0.01)
    assert len(list(csv.DictReader(text.splitlines()))) == 3
