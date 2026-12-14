# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
#
# SPDX-FileCopyrightText: 2026 University of Strasbourg
#
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Check the first simulation through the public fpp command."""

from __future__ import annotations

import hashlib
import json
import shlex
import subprocess
from pathlib import Path
from unittest import mock

import pytest

from feelpp.simulate import cli

DEFAULT = Path("feelppdb/toolboxes/solid/cantilever")
RUN = ["run", "solid", "cantilever"]


@pytest.fixture
def isolated(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Prevent host software from affecting runtime selection."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cli, "_host_profile", lambda: None)
    monkeypatch.setattr(cli.shutil, "which", lambda name: None)
    monkeypatch.setattr(cli, "_probe", lambda args: "")
    return tmp_path


def test_catalog_and_examples(capsys: pytest.CaptureFixture[str]) -> None:
    """Tie the exported snapshot to the image matrix and the real global CFG directory."""
    assert cli.main(["catalog"]) == 0
    data = json.loads(capsys.readouterr().out)
    assert data == cli.catalog()
    assert cli.main(["list"]) == 0
    assert "fpp run solid cantilever" in capsys.readouterr().out
    repo = Path(__file__).resolve().parents[2]
    plan = json.loads((repo / ".github/plan-ci.json").read_text())
    targets = plan["profiles"]["images"]["catalog"]
    for name, profile in data["profiles"].items():
        target = targets[profile["target"]]
        assert name == target["dist"]
        assert profile["version"] == target["version"]
        if profile["scope"] == "distribution":
            assert profile["sif_tag"] == profile["docker"] + "-sif"
            assert profile["commit"] == data["commit"]
        else:
            assert profile["scope"] == ("full" if target["ci_full"] == "true" else "core")
            assert profile["docker"].endswith("-sha-" + profile["commit"][:7])
    case = data["examples"]["solid cantilever"]
    cfg = repo / case["config"].split("/testcases/")[1]
    assert cli._cfg_directory(cfg) == case["directory"] == "toolboxes/solid/cantilever"


@pytest.mark.parametrize("runtime", ["docker", "apptainer", "native"])
@pytest.mark.parametrize("name", ["noble", "resolute", "trixie"])
def test_dry_run(
    isolated: Path, runtime: str, name: str, capsys: pytest.CaptureFixture[str]
) -> None:
    """Preview each profile without running anything or creating output."""
    with mock.patch.object(subprocess, "run") as process:
        assert cli.main([*RUN, "--dry-run", "--profile", name, "--runtime", runtime]) == 0
        process.assert_not_called()
    assert not (isolated / "feelppdb").exists()
    text = capsys.readouterr().out
    profile = cli.catalog()["profiles"][name]
    launch = shlex.split(text.splitlines()[-1])
    example = cli.catalog()["examples"]["solid cantilever"]
    assert Path(launch[-5]).name == "feelpp_toolbox_solid"
    assert launch[-4:-1] == ["--config-file", example["config"], "--directory"]
    if runtime == "native":
        assert launch[-1] == str(isolated / DEFAULT)
    else:
        assert launch[-1] == "/results"
        assert str(isolated / DEFAULT) + ":/results" in launch
    if runtime == "docker":
        assert "@" + profile["digest"] in text and "--pull=never" in text
    elif runtime == "apptainer":
        assert "oras://" in text and profile["sif_tag"] in text
    else:
        assert "feelpp-toolboxes-data=" + profile["package"] in text


def test_ready_native_precedes_containers(isolated: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Read the installed global directory and propagate the solver status."""
    data = cli.catalog()
    cfg = isolated / "case.cfg"
    cfg.write_text("directory = my/beam # relative\n[solid]\ndirectory=ignored\n")
    data["examples"]["solid cantilever"]["config"] = str(cfg)
    monkeypatch.setattr(cli, "catalog", lambda: data)
    monkeypatch.setattr(cli, "_host_profile", lambda: "trixie")
    monkeypatch.setattr(cli, "_native_ready", lambda *args: True)
    monkeypatch.setattr(cli.shutil, "which", lambda name: name)
    with mock.patch.object(subprocess, "run") as process:
        process.return_value.returncode = 7
        assert cli.main(RUN) == 7
        assert process.call_args.args[0][0] == "/usr/bin/feelpp_toolbox_solid"
        assert process.call_args.args[0][-1] == str(isolated / "feelppdb/my/beam")


def test_no_implicit_download_or_overwrite(isolated: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Declining setup and existing results must both prevent a launch."""
    monkeypatch.setattr(cli.shutil, "which", lambda name: name)
    monkeypatch.setattr(cli.sys.stdin, "isatty", lambda: False)
    with mock.patch.object(subprocess, "run") as process:
        assert cli.main(RUN) == 2
        monkeypatch.setattr(cli.sys.stdin, "isatty", lambda: True)
        monkeypatch.setattr("builtins.input", lambda question: "no")
        assert cli.main(RUN) == 2
        existing = isolated / DEFAULT
        existing.mkdir(parents=True)
        (existing / "result").write_text("keep")
        with pytest.raises(SystemExit):
            cli.main(RUN)
        assert (existing / "result").read_text() == "keep"
        process.assert_not_called()


@pytest.mark.parametrize("runtime", ["native", "docker", "apptainer"])
def test_verbose_launch(
    isolated: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    runtime: str,
) -> None:
    """Trace the exact launch arguments before running, even with shell metacharacters."""
    monkeypatch.setattr(cli, "select", lambda *a, **kw: (runtime, "noble", True))
    args = [*RUN, "--output", "beam's results $1"]

    def launch(command: list[str], check: bool) -> subprocess.CompletedProcess[bytes]:
        assert not check
        trace = capsys.readouterr().err
        assert len(trace.splitlines()) == 1
        assert shlex.split(trace) == command
        return subprocess.CompletedProcess(command, 7)

    with mock.patch.object(subprocess, "run", side_effect=launch) as process:
        assert cli.main([*args, "-v", "--dry-run"]) == 0
        preview = capsys.readouterr()
        assert preview.err == ""
        process.assert_not_called()
        assert cli.main([*args, "-v"]) == 7
        process.assert_called_once()
        assert shlex.split(preview.out.splitlines()[-1]) == process.call_args.args[0]
        assert capsys.readouterr().err == ""


def test_verbose_download(
    isolated: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Show the pull only after consent, followed by the real container command."""
    monkeypatch.setattr(cli.shutil, "which", lambda name: name)
    monkeypatch.setattr(cli.sys.stdin, "isatty", lambda: True)
    with (
        mock.patch("builtins.input", side_effect=["n", "y"]),
        mock.patch.object(subprocess, "run") as process,
    ):
        assert cli.main([*RUN, "--verbose"]) == 2
        assert capsys.readouterr().err == ""
        process.assert_not_called()
        process.return_value.returncode = 0
        assert cli.main([*RUN, "--verbose"]) == 0
        commands = [call.args[0] for call in process.call_args_list]
        assert [cmd[:2] for cmd in commands] == [["docker", "pull"], ["docker", "run"]]
        assert [shlex.split(line) for line in capsys.readouterr().err.splitlines()] == commands


def test_cached_image_and_quoted_path(
    isolated: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Preserve whitespace in a Docker bind argument."""
    work = isolated / "a folder with spaces"
    work.mkdir()
    monkeypatch.chdir(work)
    monkeypatch.setattr(cli.shutil, "which", lambda name: name)
    monkeypatch.setattr(cli, "_probe", lambda args: "cached")
    with mock.patch.object(subprocess, "run") as process:
        process.return_value.returncode = 0
        assert cli.main(RUN) == 0
        assert capsys.readouterr().err == ""
        assert process.call_count == 1
        args = process.call_args.args[0]
        assert args[:2] == ["docker", "run"]
        assert str(work / DEFAULT) + ":/results" in args


def test_verify_sif_before_execution(isolated: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A corrupt SIF cannot be previewed as usable or executed."""
    profile = dict(cli.catalog()["profiles"]["noble"])
    Path(profile["sif"]).write_bytes(b"test")
    monkeypatch.setattr(cli.shutil, "which", lambda name: name)
    with mock.patch.object(subprocess, "run") as process:
        with pytest.raises(SystemExit):
            cli.main(RUN)
        with pytest.raises(SystemExit):
            cli.main([*RUN, "--dry-run", "--runtime", "apptainer"])
        process.assert_not_called()
    profile["sif_sha256"] = hashlib.sha256(b"test").hexdigest()
    cli._verify_sif(profile)


@pytest.mark.parametrize("args", [["--profile", "mpich"], ["--profile", "openmpi5"]])
def test_unavailable_profile(isolated: Path, args: list[str]) -> None:
    """Reject Spack profiles with no compatible packaged example."""
    with pytest.raises(SystemExit):
        cli.main([*RUN, *args])


def test_unknown_case(isolated: Path) -> None:
    """Only allow catalog entries."""
    with pytest.raises(SystemExit):
        cli.main(["run", "solid", "../other"])


@pytest.mark.parametrize("runtime", ["native", "docker", "apptainer"])
def test_output_replaces_case_path(
    isolated: Path, runtime: str, capsys: pytest.CaptureFixture[str]
) -> None:
    """A custom output is the final case directory in all runtimes."""
    custom = isolated / "another run"
    args = [*RUN, "--runtime", runtime, "--profile", "noble", "--dry-run"]
    assert cli.main([*args, "--output", custom.name]) == 0
    launch = shlex.split(capsys.readouterr().out.splitlines()[-1])
    assert str(custom) + ("" if runtime == "native" else ":/results") in launch
    assert not custom.exists()


@pytest.mark.parametrize("host", ["bookworm", "jammy", None])
def test_unsupported_host(
    isolated: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    host: str | None,
) -> None:
    """Avoid recommending Ubuntu packages on an incompatible host."""
    monkeypatch.setattr(cli, "_host_profile", lambda: host)
    with pytest.raises(SystemExit) as exc:
        cli.main([*RUN, "--runtime", "native"])
    assert exc.value.code == 2
    assert "apt install" not in capsys.readouterr().out


@pytest.mark.parametrize("override", [False, True])
def test_concurrent_writer(isolated: Path, monkeypatch: pytest.MonkeyPatch, override: bool) -> None:
    """A writer appearing during the pull wins the directory and prevents docker run."""
    output = isolated / ("other run" if override else DEFAULT)
    monkeypatch.setattr(cli.shutil, "which", lambda name: name)
    monkeypatch.setattr(cli.sys.stdin, "isatty", lambda: True)
    monkeypatch.setattr("builtins.input", lambda question: "yes")

    def pull(command: list[str], check: bool) -> None:
        assert command[:2] == ["docker", "pull"]
        output.mkdir(parents=True)
        (output / "result").write_text("keep")

    with (
        mock.patch.object(subprocess, "run", side_effect=pull) as process,
        pytest.raises(SystemExit) as exc,
    ):
        cli.main([*RUN, "--output", str(output)] if override else RUN)
    assert exc.value.code == 2
    process.assert_called_once()
    assert (output / "result").read_text() == "keep"


def test_invalid_sif_with_cached_docker(isolated: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Use a cached Docker image when the local Apptainer file fails validation."""
    Path(cli.catalog()["profiles"]["noble"]["sif"]).write_bytes(b"partial")
    monkeypatch.setattr(cli.shutil, "which", lambda name: name)
    monkeypatch.setattr(cli, "_probe", lambda args: "cached")
    with mock.patch.object(subprocess, "run") as process:
        process.return_value.returncode = 0
        assert cli.main([*RUN, "--output", "custom"]) == 0
        assert process.call_args.args[0][:2] == ["docker", "run"]
    assert (isolated / "custom").is_dir()
    assert not (isolated / DEFAULT).exists()


@pytest.mark.parametrize("kind", ["existing", "link"])
def test_unavailable_output(isolated: Path, monkeypatch: pytest.MonkeyPatch, kind: str) -> None:
    """Prevent reusing an empty case directory or escaping the local database."""
    monkeypatch.setattr(cli.shutil, "which", lambda name: name)
    monkeypatch.setattr(cli, "_probe", lambda args: "cached")
    if kind == "existing":
        (isolated / DEFAULT).mkdir(parents=True)
    else:
        (isolated / "feelppdb").symlink_to(isolated, target_is_directory=True)
    with mock.patch.object(subprocess, "run") as process:
        with pytest.raises(SystemExit):
            cli.main(RUN)
        process.assert_not_called()
