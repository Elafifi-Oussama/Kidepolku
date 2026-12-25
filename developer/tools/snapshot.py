"""Write data/tools.json from the engines installed on this computer.

python developer/tools/snapshot.py

Every engine of the list must be on PATH except ORCA, which is licensed separately.
"""

import json
from pathlib import Path

from kidepolku import _catalogue

TARGET = Path(__file__).parents[2] / "src/kidepolku/data/tools.json"


def main() -> None:
    """Ask each engine and save the names one per line, so changes can be reviewed."""
    data = _catalogue.snapshot()
    engines = []
    for name, shelf in data["engines"].items():
        rows = ",\n".join(
            "   " + json.dumps(row, ensure_ascii=False) for row in shelf["tools"]
        )
        head = json.dumps(shelf["version"])
        engines.append(
            f'  {json.dumps(name)}: {{"version": {head}, "tools": [\n{rows}\n  ]}}'
        )
        print(name, shelf["version"], len(shelf["tools"]))
    text = f'{{\n "note": {json.dumps(data["note"])},\n "engines": {{\n'
    text += ",\n".join(engines) + "\n }\n}\n"
    json.loads(text)
    TARGET.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
