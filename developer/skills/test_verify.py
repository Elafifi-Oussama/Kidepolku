"""Exercise the development-only verifier on disposable local copies."""

import hashlib
import json
import shutil
import tempfile
import unittest
from pathlib import Path

from verify import ROOT, verify


class InventoryTests(unittest.TestCase):
    """Reject changed instructions, implicit activation and unreviewed content."""

    def setUp(self) -> None:
        """Leave the real repository and discovery tree untouched."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        home = Path(tmp.name)
        self.base = home / "skills"
        shutil.copytree(ROOT / ".agents/skills", self.base, symlinks=True)
        self.lock = home / "skills.lock.json"
        shutil.copyfile(Path(__file__).with_name(self.lock.name), self.lock)
        self.skill = self.base / "kp-md-review"

    def test_inventory(self) -> None:
        """All reviewed files are accounted for."""
        self.assertEqual(verify(self.base, self.lock), 32)

    def test_mutation(self) -> None:
        """A single changed byte cannot pass the original lock."""
        file = self.skill / "SKILL.md"
        file.write_bytes(file.read_bytes() + b"\n")
        with self.assertRaisesRegex(ValueError, "changed"):
            verify(self.base, self.lock)

    def test_policy(self) -> None:
        """Rehashing an implicit policy does not bypass the explicit-only gate."""
        path = "agents/openai.yaml"
        changed = b"policy:\n  allow_implicit_invocation: true\n"
        (self.skill / path).write_bytes(changed)
        data = json.loads(self.lock.read_bytes())
        data["skills"][self.skill.name]["files"][path] = hashlib.sha256(changed).hexdigest()
        self.lock.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, "policy changed"):
            verify(self.base, self.lock)

    def test_unknown(self) -> None:
        """Reject extra helpers, including hidden files."""
        (self.skill / ".extra").touch()
        with self.assertRaisesRegex(ValueError, "unexpected inventory"):
            verify(self.base, self.lock)

    def test_link(self) -> None:
        """A link to identical bytes is still unreviewed."""
        file = self.skill / "LICENSE"
        target = self.base.parent / "other"
        file.rename(target)
        file.symlink_to(target)
        with self.assertRaisesRegex(ValueError, "bad file"):
            verify(self.base, self.lock)

    def test_pin(self) -> None:
        """Refuse a moving branch even with unchanged local bytes."""
        data = json.loads(self.lock.read_bytes())
        entry = data["skills"][self.skill.name]
        entry["upstream"] = entry["upstream"].rsplit("/blob/", 1)[0] + "/blob/main/SKILL.md"
        self.lock.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, "unpinned"):
            verify(self.base, self.lock)
