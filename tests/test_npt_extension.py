"""Approval, clock and state ancestry for bounded OpenMM continuations."""

from pathlib import Path
from unittest.mock import patch

import pytest

from kidepolku import ComplexRun, K, kJ_per_mol, nm, ps
from kidepolku._complex_extension import plan
from kidepolku.complex_md import ComplexSample
from kidepolku.studio._stability import keep_complex, stability


def parent(root: Path) -> ComplexRun:
    sample = ComplexSample(
        3000, 3 * ps, 300 * K, -1 * kJ_per_mol, 0 * nm, 0 * nm, 1 * nm, 0, ensemble="NPT"
    )
    (root / "complex.json").write_text("{}")
    return ComplexRun(
        root,
        (sample,),
        dict(
            every=25,
            review=dict(pose=1),
            sha256={"final.xml.gz": "digest"},
            ion_seed=42,
            velocity_seed=43,
            thermostat_seed=84,
            equilibration=dict(target_K=300, target_bar=1, barostat_seed=85),
        ),
    )


@pytest.mark.parametrize(
    "steps,every", [(1, 1), (20, 0), (11, 5), (100, True), (201, 1), (1_000_001, 1)]
)
def test_extension_bounds(tmp_path: Path, steps: int, every: int) -> None:
    with pytest.raises(ValueError, match="samples"):
        plan(parent(tmp_path), steps, every, 114)


@pytest.mark.parametrize("seed", [None, True, 0, 41, 43, 84, 85, 2147483647])
def test_seeds(tmp_path: Path, seed: int | None) -> None:
    with pytest.raises(ValueError, match="fresh"):
        plan(parent(tmp_path), 100, 1, seed)


def test_checkpoint_and_review(tmp_path: Path) -> None:
    run = parent(tmp_path)
    with pytest.raises(ValueError, match="Review"):
        run.extend_npt(steps=100, every=10, seed=114)
    with pytest.raises(ValueError, match="conditioning"):
        plan(ComplexRun(tmp_path, (), {}), 100, 10, 114)
    run.provenance["extension"] = {"block": 1}
    with pytest.raises(ValueError, match="Omit"):
        plan(run, 100, 25, 114)
    with pytest.raises(ValueError, match="stride"):
        plan(run, 100, 10, None)


def test_studio_review_is_bound_to_block(tmp_path: Path) -> None:
    run = parent(tmp_path)
    runs: dict[str, ComplexRun] = {}
    key = keep_complex(runs, run)
    request = dict(action="review", key=key, steps=1000, every=10, seed=114)
    reply = stability(request, tmp_path, runs)
    assert reply["plan"]["start_step"] == 3000
    assert reply["plan"]["end_step"] == 4000
    with pytest.raises(ValueError, match="20,000"):
        stability(dict(request, steps=21000, every=200), tmp_path, runs)
    body = dict(request, action="run", reviewed=True, review_id=reply["review_id"])
    with patch.object(ComplexRun, "extend_npt", return_value=run) as call:
        for delta in (
            dict(steps=900),
            dict(seed=116),
            dict(every=20),
            dict(reviewed=1),
            dict(directory="outside"),
            dict(key=keep_complex(runs, run)),
        ):
            with pytest.raises(ValueError, match="confirm"):
                stability(body | delta, tmp_path, runs)
        call.assert_not_called()
        stability(body, tmp_path, runs)
        assert call.call_args.kwargs["directory"].parent == tmp_path
        assert call.call_args.kwargs["seed"] == 114


def test_recorded_continuity(tmp_path: Path) -> None:
    evidence = stability({"action": "example"}, tmp_path, {})
    for i, key in enumerate(("example", "block1"), 1):
        parent_record = evidence[key]
        item = evidence[f"block{i}"]
        spec = item["record"]["extension"]
        assert spec["parent_sha256"] == parent_record["report"]["source_sha256"]
        assert (
            spec["parent_state_sha256"] == parent_record["record"]["sha256"]["final.xml.gz"]
        )
        if i == 2:
            assert (
                spec["parent_checkpoint_sha256"]
                == parent_record["record"]["sha256"]["restart.chk"]
            )
            assert spec["seed"] is None
        (stage,) = item["report"]["stages"]
        assert stage["frames"] == 100
        assert stage["times_ps"][0] == pytest.approx(i + 2.01)
        assert stage["times_ps"][-1] == i + 3
        assert stage["metrics"]["volume"]["mean"] == pytest.approx(
            (208.434531, 207.604139)[i - 1]
        )
        assert stage["metrics"]["pressure"]["sem"] is None
