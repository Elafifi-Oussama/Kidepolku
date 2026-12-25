"""Write the word tables of the two language guides from the shared word list."""

import json
from pathlib import Path

ROOT = Path(__file__).parents[1]
START, END = "<!-- words: start -->", "<!-- words: end -->"
GROUPS = (
    (("simulation",), "Simulation", "المحاكاة"),
    (("energy", "infrared"), "Molecular calculation", "الحساب الجزيئي"),
    (("fluid", "solution", "protein"), "Other kinds", "الأنواع الأخرى"),
)


def table(language: str) -> str:
    """Return one table for each group. A word appears in the first group that has it."""
    words = json.loads((ROOT / "src/kidepolku/data/words.json").read_text(encoding="utf-8"))
    rows, seen = [], set()
    for kinds, english, arabic in GROUPS:
        rows += [f"### {english if language == 'en' else arabic}", ""]
        rows += (
            ["| Word | Example | Meaning |"]
            if language == "en"
            else ["| الكلمة | مثال | المعنى |"]
        )
        rows.append("| --- | --- | --- |")
        for word, row in words.items():
            if word in seen or not (row["kinds"] == ["*"] or set(kinds) & {*row["kinds"]}):
                continue
            seen.add(word)
            rows.append(f"| `{word}` | `{row['example']}` | {row[language]} |")
        rows.append("")
    return "\n".join(rows)


def main() -> None:
    """Replace the part between the two marks in each guide."""
    for name, language in (
        ("KIDEPOLKU_LANGUAGE.md", "en"),
        ("KIDEPOLKU_LANGUAGE_AR.md", "ar"),
    ):
        path = ROOT / "docs" / name
        text = path.read_text(encoding="utf-8")
        before, rest = text.split(START, 1)
        after = rest.split(END, 1)[1]
        new = f"{before}{START}\n\n{table(language)}\n{END}{after}"
        path.write_text(new, encoding="utf-8")


if __name__ == "__main__":
    main()
