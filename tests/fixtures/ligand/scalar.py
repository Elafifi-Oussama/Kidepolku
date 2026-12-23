"""Independent scalar reference for the frozen S-butanol control.

Read the original external Sage 2.2.1 OFFXML (Open Force Field Initiative,
CC BY 4.0), a saved V27 SDF and V28 CSV. No Kidepolku or engine imports.
The map-order paths below follow the explicit C-C(O)-C-C tree.
"""

import hashlib
import json
import math
import sys
from itertools import combinations
from pathlib import Path
from xml.etree import ElementTree


def reference(field: Path, sdf: Path, charges: Path) -> dict[str, object]:
    hashes = [hashlib.sha256(p.read_bytes()).hexdigest() for p in (field, sdf, charges)]
    assert hashes == [
        "124f46daf213453d33d773497c35b34f29e752a42b658223355072663ba05a47",
        "ec3dfb9b6c2dc1065647a07e4a71c1af975042aa0e8b1ab0d89cebe44f7413ff",
        "fca036ee52bada12e139bf52a5b9cc41e8a5785b8f4a256c65fbc08d27ed05e8",
    ]
    params = {
        node.attrib["id"]: node.attrib
        for node in ElementTree.parse(field).iter()
        if "id" in node.attrib
    }

    def v(term: str, field: str) -> float:
        return float(params[term][field].split()[0])

    q = [float(line.split(",")[-1]) for line in charges.read_text().splitlines()[1:]]
    xyz = [
        list(map(float, line.split()[:3])) for line in sdf.read_text().splitlines()[4:19]
    ]
    elements = "CCOCC" + "H" * 10
    lj = [
        "n16",
        "n16",
        "n19",
        "n16",
        "n16",
        "n2",
        "n2",
        "n2",
        "n3",
        "n12",
        "n2",
        "n2",
        "n2",
        "n2",
        "n2",
    ]
    neighbours = [set[int]() for _ in xyz]
    for child, parent in enumerate([1, 2, 2, 4, 1, 1, 1, 2, 3, 4, 4, 5, 5, 5], 1):
        neighbours[child].add(parent - 1)
        neighbours[parent - 1].add(child)
    paths: list[tuple[int, ...]] = [(i,) for i in range(15)]
    spans: dict[tuple[int, int], int] = {}
    terms = []
    for depth in (1, 2, 3):
        paths = [(*p, j) for p in paths for j in sorted(neighbours[p[-1]]) if j not in p]
        for p in paths:
            i, j = p[0], p[-1]
            if j < i:
                continue
            spans[i, j] = depth
            ends = "".join(sorted(elements[i] + elements[j]))
            if depth == 1:
                term = {"CC": "b1", "CH": "b84", "CO": "b14", "HO": "b88"}[ends]
            elif depth == 2:
                term = "a28" if p[1] == 2 else ("a2" if ends == "HH" else "a1")
            elif 2 in p[1:3]:
                term = "t93" if ends == "HH" else "t94"
            else:
                term = {"HH": "t3", "CH": "t4", "CC": "t2", "HO": "t9", "CO": "t1"}[ends]
            terms.append((p, term))

    def diff(i: int, j: int) -> list[float]:
        return [a - b for a, b in zip(xyz[i], xyz[j], strict=True)]

    def dot(u: list[float], w: list[float]) -> float:
        return sum(x * y for x, y in zip(u, w, strict=True))

    def angle(u: list[float], w: list[float]) -> float:
        return math.acos(max(-1.0, min(1.0, dot(u, w) / math.sqrt(dot(u, u) * dot(w, w)))))

    def energy() -> float:
        total = 0.0
        for path, term in terms:
            a, b = path[:2]
            if len(path) == 2:
                total += (
                    0.5
                    * v(term, "k")
                    * (math.dist(xyz[a], xyz[b]) - v(term, "length")) ** 2
                )
            elif len(path) == 3:
                total += (
                    0.5
                    * v(term, "k")
                    * (angle(diff(a, b), diff(path[2], b)) - math.radians(v(term, "angle")))
                    ** 2
                )
            else:
                c, d = path[2:]
                axis = diff(c, b)

                def project(u: list[float], axis: list[float]) -> list[float]:
                    ratio = dot(u, axis) / dot(axis, axis)
                    return [x - ratio * y for x, y in zip(u, axis, strict=True)]

                phi = angle(project(diff(a, b), axis), project(diff(d, c), axis))
                for suffix in ("1", "2", "3", "4"):
                    if "k" + suffix in params[term]:
                        total += (
                            v(term, "k" + suffix)
                            / v(term, "idivf" + suffix)
                            * (
                                1
                                + math.cos(
                                    v(term, "periodicity" + suffix) * phi
                                    - math.radians(v(term, "phase" + suffix))
                                )
                            )
                        )
        coulomb = 0.0
        for i, j in combinations(range(15), 2):
            sep = spans.get((i, j), 4)
            if sep < 3:
                continue
            r = math.dist(xyz[i], xyz[j])
            eps = math.sqrt(v(lj[i], "epsilon") * v(lj[j], "epsilon"))
            s = ((v(lj[i], "rmin_half") + v(lj[j], "rmin_half")) / r) ** 6
            total += (0.5 if sep == 3 else 1.0) * eps * s * (s - 2)
            coulomb += (
                (0.8333333333 if sep == 3 else 1.0) * 1389.35457644382 * q[i] * q[j] / r
            )
        return total * 4.184 + coulomb

    h = 1e-5  # angstrom
    forces = []
    for row in xyz:
        f = []
        for i in range(3):
            old = row[i]
            row[i] = old + h
            plus = energy()
            row[i] = old - h
            minus = energy()
            row[i] = old
            f.append(-10 * (plus - minus) / (2 * h))
        forces.append(f)
    return dict(sha256=hashes, energy_kJ_mol=energy(), forces_kJ_mol_nm=forces)


if __name__ == "__main__":
    print(
        json.dumps(
            reference(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])), indent=2
        )
    )
