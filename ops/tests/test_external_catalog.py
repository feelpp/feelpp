# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Exercise Toolbox studies through fpp without a solver or network access."""

from __future__ import annotations

import hashlib
import io
import json
import shlex
import urllib.error
from pathlib import Path
from unittest.mock import patch

import pytest
from feelpp.simulate import _external, cli

KEY = "fluid stokes-layer"
RUN = ["run", *KEY.split()]
CFG = b"directory=toolboxes/fluid/layer\n[fluid]\nfilename=$cfgdir/model.json\n"
FILES = {"layer.cfg": CFG, "model.json": b"{}", "layer.geo": b"// mesh\n"}
BASE = f"{_external.API}/{cli.catalog()['release']}"


@pytest.fixture
def study(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Supply one reviewed case beside a local catalog and emulate native Fluid."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cli, "_host_profile", lambda: "noble")
    monkeypatch.setattr(cli, "_native_ready", lambda *_: True)
    monkeypatch.setattr(cli.shutil, "which", lambda s: s if s in ("srun", "sbatch") else None)
    monkeypatch.delenv("SLURM_JOB_ID", raising=False)
    monkeypatch.delenv("FEELPP_SIF", raising=False)
    folder = tmp_path / "fluid/stokes-layer"
    folder.mkdir(parents=True)
    for name, content in FILES.items():
        (folder / name).write_bytes(content)
    recipe = {
        "config": "layer.cfg",
        "directory": "toolboxes/fluid/layer",
        "profiles": ["noble"],
        "files": {name: hashlib.sha256(raw).hexdigest() for name, raw in FILES.items()},
    }
    manifest = {
        "schema": "feelpp-toolbox/v1",
        "release": cli.catalog()["release"],
        "examples": {KEY: recipe},
    }
    path = tmp_path / "catalog.json"
    path.write_text(json.dumps(manifest))
    return path


@pytest.mark.parametrize(
    ("runtime", "pin"),
    [
        ("native", "feelpp-toolboxes-electric=0.112.1-1"),
        ("docker", "sha256:a30bc25a7179134760e4ac73d23b708385372a36d710af119476e904f752db6f"),
        ("apptainer", "noble-v0.112.1-sif"),
    ],
)
def test_release_specific_study(
    study: Path,
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
    runtime: str,
    pin: str,
) -> None:
    """Select the study URL, solver and image together, with no release fallback."""
    monkeypatch.setattr(cli, "_native_ready", lambda *_: False)
    data = json.loads(study.read_text())
    data["release"] = "v0.112.1"
    data["examples"]["electric winding"] = data["examples"].pop(KEY)
    study.write_text(json.dumps(data))
    (study.parent / "electric").mkdir()
    (study.parent / "fluid/stokes-layer").rename(study.parent / "electric/winding")
    url = f"{_external.API}/v0.112.1/catalog.json"
    args = ["run", "electric", "winding", "--runtime", runtime, "--dry-run"]
    with patch.object(_external, "download", return_value=study.read_bytes()) as fetch:
        assert cli.main(["electric", "list", "--release", "v0.112.1", "--online"]) == 0
        assert "fpp --release 0.112.1 run electric winding" in capsys.readouterr().out.splitlines()
        assert cli.main(["--release", "0.112.1", *args]) == 0
        output = capsys.readouterr().out
        assert pin in output and "feelpp_toolbox_electric" in output
        assert [call.args[0] for call in fetch.call_args_list] == [url, url]
    with patch.object(_external, "download", side_effect=AssertionError):
        local = [*args, "--catalog", str(study)]
        assert cli.main([*local, "--release", "0.112.1"]) == 0
        with pytest.raises(SystemExit, match="2"):
            cli.main(local)
        assert "Expected a Toolbox v1 catalog for v0.112.0" in capsys.readouterr().err
    assert not (study.parent / "feelppdb").exists()


def test_offline_list_and_run(study: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Stage only checked inputs under the configured directory before launching."""
    with (
        patch("urllib.request.urlopen", side_effect=AssertionError),
        patch("subprocess.run") as run,
    ):
        run.return_value.returncode = 7
        assert cli.main(["fluid", "list", "--catalog", str(study)]) == 0
        lines = capsys.readouterr().out.splitlines()
        assert "fpp run " + KEY in lines
        assert "fpp run fluid cfd1" in lines
        assert not any("solid" in line for line in lines)
        assert cli.main([*RUN, "--catalog", str(study)]) == 7
        folder = study.parent / "feelppdb/toolboxes/fluid/layer"
        assert {f.name: f.read_bytes() for f in (folder / "inputs").iterdir()} == FILES
        assert run.call_args.args[0] == [
            "/usr/bin/feelpp_toolbox_fluid",
            "--config-file",
            str(folder / "inputs/layer.cfg"),
            "--directory",
            str(folder),
        ]
        with pytest.raises(SystemExit, match="2"):
            cli.main([*RUN, "--catalog", str(study)])
        run.assert_called_once()


def test_online_lookup(study: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Only request the manifest for listing and planning, then fetch the selected inputs."""
    urls = []
    replies = {f"{BASE}/catalog.json": study.read_bytes()}
    replies.update({f"{BASE}/fluid/stokes-layer/{k}": v for k, v in FILES.items()})

    def fetch(url: str, *, timeout: int) -> io.BytesIO:
        urls.append(url)
        body = io.BytesIO(replies[url])
        body.geturl = lambda: url
        return body

    with patch("urllib.request.urlopen", side_effect=fetch), patch("subprocess.run") as run:
        run.return_value.returncode = 0
        assert cli.main(["list", "--online"]) == 0
        assert "fpp run " + KEY in capsys.readouterr().out
        assert cli.main([*RUN, "--dry-run"]) == 0
        assert f"{BASE}/fluid/stokes-layer" in capsys.readouterr().out
        assert urls == [f"{BASE}/catalog.json"] * 2
        assert not Path("feelppdb").exists()
        run.assert_not_called()
        assert cli.main([*RUN, "--slurm", "sbatch", "--output", "batch"]) == 0
        assert set(urls[2:]) == set(replies)
        assert run.call_args.args[0][0] == "sbatch"
        assert str(Path("batch/inputs/layer.cfg").resolve()) in shlex.split(
            run.call_args.args[0][-1]
        )
        assert Path("batch/inputs/layer.cfg").read_bytes() == CFG


@pytest.mark.parametrize("runtime", ["docker", "apptainer"])
def test_container_paths(study: Path, runtime: str, capsys: pytest.CaptureFixture[str]) -> None:
    """Mount external inputs with the same layout as verified Girder studies."""
    assert cli.main([*RUN, "--catalog", str(study), "--runtime", runtime, "--dry-run"]) == 0
    assert "--config-file /results/inputs/layer.cfg --directory /results" in capsys.readouterr().out
    assert not Path("feelppdb").exists()


@pytest.mark.parametrize(
    "edit",
    [
        {"program": "other"},
        {"options": ["--flag"]},
        {"packages": ["other"]},
        {"directory": "../outside"},
        {"directory": "/absolute"},
        {"profiles": ["other"]},
        {"profiles": ["openmpi5"]},
        {"config": "../layer.cfg"},
        {"files": {"layer.cfg": "bad"}},
        {"files": {"layer.cfg": "0" * 64, "../a.geo": "f" * 64}},
        {"directory": "wrong/path"},
    ],
)
def test_bad_recipe(study: Path, edit: dict) -> None:
    """Reject overrides, traversal, bad hashes and mismatched CFG settings before reservation."""
    data = json.loads(study.read_text())
    data["examples"][KEY].update(edit)
    study.write_text(json.dumps(data))
    with patch("subprocess.run", side_effect=AssertionError), pytest.raises(SystemExit, match="2"):
        cli.main([*RUN, "--catalog", str(study)])
    assert not Path("feelppdb").exists()


@pytest.mark.parametrize(
    "bad",
    [
        '{"schema":0}',
        '{"schema":0,"schema":1}',
        "[]",
        "not json",
    ],
)
def test_bad_document(study: Path, bad: str) -> None:
    study.write_text(bad)
    with pytest.raises(SystemExit, match="2"):
        cli.main(["list", "--catalog", str(study)])


def test_wrong_release_and_shadowing(study: Path) -> None:
    data = json.loads(study.read_text())
    for bad in ({"release": "v0.109.0"}, {"examples": {"fluid cfd1": data["examples"][KEY]}}):
        study.write_text(json.dumps(data | bad))
        with pytest.raises(SystemExit, match="2"):
            cli.main(["list", "--catalog", str(study)])


def test_no_implicit_overrides(study: Path) -> None:
    """An existing name works offline even when the external site is unavailable."""
    with patch("urllib.request.urlopen", side_effect=AssertionError):
        assert cli.main(["run", "fluid", "cfd1", "--runtime", "docker", "--dry-run"]) == 0
        assert cli.main(["list"]) == 0
        assert cli.main(["catalog"]) == 0
        with pytest.raises(SystemExit, match="2"):
            cli.main(["run", "fluid", "../unknown"])
    with (
        patch("urllib.request.urlopen", side_effect=urllib.error.URLError("offline")),
        pytest.raises(SystemExit, match="2"),
    ):
        cli.main(RUN)
    assert not Path("feelppdb").exists()


def test_failed_download(study: Path) -> None:
    """A truncated or mismatched response must leave the output directory untouched."""
    with (
        patch.object(_external, "download", side_effect=[study.read_bytes(), b"corrupt"]),
        patch("subprocess.run", side_effect=AssertionError),
        pytest.raises(SystemExit, match="2"),
    ):
        cli.main(RUN)
    assert not Path("feelppdb").exists()


def test_local_input_validation(study: Path) -> None:
    """Check all local overrides in preview mode too. Never follow input symlinks."""
    directory = study.parent / "fluid/stokes-layer"
    args = [*RUN, "--catalog", str(study), "--dry-run"]
    (directory / "layer.geo").write_text("different")
    with pytest.raises(SystemExit, match="2"):
        cli.main(args)
    for name, raw in FILES.items():
        (study.parent / name).write_bytes(raw)
    assert cli.main([*args, "--inputs", "."]) == 0
    (directory / "layer.geo").unlink()
    (directory / "layer.geo").symlink_to(study.parent / "layer.geo")
    with pytest.raises(SystemExit, match="2"):
        cli.main(args)
