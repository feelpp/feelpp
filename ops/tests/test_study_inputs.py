# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
#
# SPDX-FileCopyrightText: 2026 University of Strasbourg
#
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Verify input preparation and launcher arguments without network access or a solver."""

from __future__ import annotations

import hashlib
import io
import json
import shlex
import zipfile
from pathlib import Path
from unittest.mock import patch

import pytest
from feelpp.simulate import cli

RUN = ["run", "solid", "pendulum-2d"]
CFG = "pendulum2D.cfg"
FILES = {CFG: b"directory=toolboxes/solid/pendulum2D\n", "model.json": b"{}"}


def _zip() -> bytes:
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, "w") as archive:
        for name, data in FILES.items():
            archive.writestr(zipfile.ZipInfo("inputs/" + name), data)
        archive.writestr(zipfile.ZipInfo("inputs/unused.cfg"), "unused")
        archive.writestr(zipfile.ZipInfo("inputs/../../outside"), "outside")
        archive.writestr(zipfile.ZipInfo("results/output"), "unused")
    return stream.getvalue()


@pytest.fixture
def study(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Use a small pinned archive and a simulated installation."""
    monkeypatch.chdir(tmp_path)
    for name in ("SLURM_JOB_ID", "FEELPP_DATADIR", "FEELPP_SIF"):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setattr(cli, "_host_profile", lambda: "noble")
    monkeypatch.setattr(cli, "_native_ready", lambda *_: True)
    monkeypatch.setattr(cli.shutil, "which", lambda s: s if s in ("srun", "sbatch") else None)
    data = cli.catalog()
    archive = data["examples"]["solid pendulum-2d"]["input_archive"]
    blob = _zip()
    archive.update(
        bytes=len(blob),
        sha256=hashlib.sha256(blob).hexdigest(),
        files={name: hashlib.sha256(raw).hexdigest() for name, raw in FILES.items()},
    )
    monkeypatch.setattr(cli, "catalog", lambda: data)
    return tmp_path


def test_download_stages_only_verified_files(study: Path) -> None:
    """Keep the original fields and unrelated ZIP members out of a fresh simulation."""
    output = study / "feelppdb/toolboxes/solid/pendulum2D"
    with (
        patch("urllib.request.urlopen", return_value=io.BytesIO(_zip())) as download,
        patch("subprocess.run") as launch,
    ):
        launch.return_value.returncode = 0
        assert cli.main(RUN) == 0
    assert download.call_count == 1
    assert download.call_args.args[0].startswith("https://girder.math.unistra.fr/api/v1/file/")
    assert {p.name: p.read_bytes() for p in (output / "inputs").iterdir()} == FILES
    assert not (output / "results").exists()
    assert not (study / "outside").exists()
    assert launch.call_args.args[0] == [
        "/usr/bin/feelpp_toolbox_solid",
        "--solid.pc-type=lu",
        "--config-file",
        str(output / "inputs" / CFG),
        "--directory",
        str(output),
    ]


@pytest.mark.parametrize("client", ["srun", "sbatch"])
def test_local_copy_survives_submission(study: Path, client: str) -> None:
    """Make staged files independent of the submitter's working directory."""
    for name, data in FILES.items():
        (study / name).write_bytes(data)
    output = study / "custom"
    with (
        patch("urllib.request.urlopen", side_effect=AssertionError),
        patch("subprocess.run") as launch,
    ):
        launch.return_value.returncode = 0
        assert cli.main([*RUN, "--inputs", ".", "--output", "custom", "--slurm", client]) == 0
    argv = launch.call_args.args[0]
    assert argv[0] == client
    assert f"--chdir={output}" in argv
    solver = shlex.split(argv[-1]) if client == "sbatch" else argv
    assert solver[solver.index("--config-file") + 1] == str(output / "inputs" / CFG)
    (study / CFG).unlink()
    assert (output / "inputs" / CFG).read_bytes() == FILES[CFG]


@pytest.mark.parametrize("mode", ["download", "modified", "missing", "occupied", "link", "unsafe"])
def test_rejected_study_preserves_output(study: Path, mode: str) -> None:
    """Invalid or missing inputs and pre-existing outputs must prevent execution."""
    args = [*RUN, "--output", "custom"]
    folder = study / "custom"
    if mode == "occupied":
        folder.mkdir()
    elif mode == "unsafe":
        cli.catalog()["examples"]["solid pendulum-2d"]["input_archive"]["files"]["../bad.cfg"] = ""
    elif mode != "download":
        args += ["--inputs", "."]
        (study / "model.json").write_bytes(FILES["model.json"])
        if mode == "modified":
            (study / CFG).write_bytes(b"edited")
        elif mode == "link":
            (study / CFG).symlink_to("model.json")
    with (
        patch("urllib.request.urlopen", return_value=io.BytesIO(b"wrong")) as download,
        patch("subprocess.run", side_effect=AssertionError),
        pytest.raises(SystemExit, match="2"),
    ):
        cli.main(args)
    assert download.call_count == int(mode == "download")
    assert folder.exists() == (mode == "occupied")
    assert not (study / "bad.cfg").exists()


def test_one_cfg_two_variants(study: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Map the T9 path to two commands while keeping their meshes and outputs separate."""
    folder = study / "toolboxes/modules/csm/examples/sheet-rounding"
    folder.mkdir(parents=True)
    (folder / "T9.cfg").touch()
    assert cli.main(["solid", "scan", "--json"]) == 0
    (row,) = json.loads(capsys.readouterr().out)
    assert row["commands"] == ["fpp run solid sheet-rounded", "fpp run solid sheet-sharp"]
    for variant, geometry in (("rounded", "T9_3"), ("sharp", "T9_1")):
        with patch("urllib.request.urlopen", side_effect=AssertionError):
            assert (
                cli.main(["run", "solid", f"sheet-{variant}", "--runtime", "docker", "--dry-run"])
                == 0
            )
        command = shlex.split(capsys.readouterr().out.splitlines()[-1])
        assert f"{study}/feelppdb/toolboxes/solid/sheet-rounding/{geometry}/P2:/results" in command
        assert "/results/inputs/T9.cfg" in command
        assert ("--solid.mesh.filename=/results/inputs/T9_1.geo" in command) == (variant == "sharp")
    assert not (study / "feelppdb").exists()


def test_winch_batch_keeps_json_as_one_argument(
    study: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Preserve the measured P1 rotation patch through the batch shell."""
    args = ["run", "solid", "winch", "--slurm", "sbatch", "--runtime", "apptainer", "--dry-run"]
    assert cli.main(args) == 0
    batch = shlex.split(capsys.readouterr().out.splitlines()[-1])
    solver = shlex.split(batch[-1])
    assert "--case.discretization=P1" in solver
    assert "--solve-quasi-static.variable-step=0.001" in solver
    assert '--solid.json.merge_patch={"Parameters":{"rotation":{"value":"0.003"}}}' in solver
    assert not list(study.iterdir())


def test_installed_cfg_cannot_be_substituted(study: Path) -> None:
    """A local folder is only valid for a manual study with known digests."""
    with pytest.raises(SystemExit, match="2"):
        cli.main(["run", "solid", "le10", "--inputs", ".", "--dry-run"])
    assert not list(study.iterdir())
