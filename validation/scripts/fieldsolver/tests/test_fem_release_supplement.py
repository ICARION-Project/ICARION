# ICARION: Ion Collision And Reaction IntegratiON
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (c) 2026 Christoph Schaefer
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import run_fem_release_supplement as supplement


@pytest.mark.parametrize("report", [{}, {"status": "PASS", "checks": []},
    {"status": "PASS", "checks": [{"status": "FAIL"}]},
    {"status": "FAIL", "checks": [{"status": "PASS"}]}])
def test_reject_incomplete_or_failed_report(report):
    with pytest.raises(ValueError):
        supplement.validate_summary(report)


def test_accept_successful_report():
    supplement.validate_summary({"status": "PASS", "checks": [{"status": "PASS"}]})


def test_all_campaigns_required(tmp_path):
    args = SimpleNamespace(fieldsolver=Path("solver"), elmergrid=Path("grid"),
                           elmersolver=Path("elmer"), elmer_modules=None)
    rows = list(supplement.campaigns(args, tmp_path))
    assert [name for name, _ in rows] == ["spherical", "elmer_matching", "elmer_separate"]
    assert rows[-1][1][-4:-2] == ["--external-mesh-scale", "0.9"]
    assert all("--cases" not in command for _, command in rows)


def test_dirty_source_fails_before_launch(tmp_path, monkeypatch):
    monkeypatch.setattr(supplement, "source_identity", lambda: {"commit": "abc", "status": "dirty"})
    args = SimpleNamespace(output_dir=tmp_path / "audit", allow_dirty=False)
    assert supplement.run(args) == 1
    report = json.loads((args.output_dir / "summary.json").read_text())
    assert report["status"] == "FAIL"
    assert report["campaigns"] == []
    with pytest.raises(FileExistsError):
        supplement.run(args)


@pytest.mark.parametrize("dirty,exitcode,expected", [
    (False, 0, "PASS"), (True, 0, "DIAGNOSTIC_PASS"), (False, 1, "FAIL")])
def test_orchestration(tmp_path, monkeypatch, dirty, exitcode, expected):
    monkeypatch.setattr(supplement, "source_identity", lambda: {
        "commit": "abc", "status": "dirty" if dirty else ""})
    monkeypatch.setattr(supplement, "sha256", lambda path: "test-hash")
    def execute(command, **kwargs):
        directory = Path(command[-1])
        directory.mkdir()
        (directory / "summary.json").write_text(json.dumps({
            "status": "PASS", "checks": [{"status": "PASS"}]}))
        return SimpleNamespace(returncode=exitcode)
    monkeypatch.setattr(supplement.subprocess, "run", execute)
    args = SimpleNamespace(output_dir=tmp_path / "audit", allow_dirty=dirty,
        fieldsolver=Path("solver"), elmergrid=Path("grid"),
        elmersolver=Path("elmer"), elmer_modules=None)
    assert supplement.run(args) == (1 if exitcode else 0)
    report = json.loads((args.output_dir / "summary.json").read_text())
    assert report["status"] == expected
    assert len(report["campaigns"]) == (1 if exitcode else 3)
