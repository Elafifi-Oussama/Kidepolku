"""Run native Vina in a separate process so a native exit cannot kill Studio."""

import json
from importlib import import_module
from pathlib import Path


def main() -> None:
    config = json.loads(Path("search.json").read_text())
    engine = import_module("vina").Vina(
        sf_name="vina", cpu=1, seed=config["seed"], verbosity=0
    )
    engine.set_receptor("receptor.pdbqt")
    engine.set_ligand_from_file("ligand.pdbqt")
    engine.compute_vina_maps(
        center=config["center_angstrom"], box_size=config["box_angstrom"]
    )
    engine.dock(exhaustiveness=config["exhaustiveness"], n_poses=config["max_poses"])
    options = dict(n_poses=config["max_poses"], energy_range=config["range_kcal_per_mol"])
    output = engine.poses(**options)
    scores = engine.energies(**options)
    if not output.strip() or not len(scores):
        raise RuntimeError("Vina returned no poses.")
    Path("poses.pdbqt").write_text(output, encoding="ascii")
    Path("energies.json").write_text(
        json.dumps(scores.tolist(), allow_nan=False), encoding="ascii"
    )


if __name__ == "__main__":
    main()
