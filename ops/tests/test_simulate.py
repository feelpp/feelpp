# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
#
# SPDX-FileCopyrightText: 2026 University of Strasbourg
#
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Check packaged examples through the public fpp command."""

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
    for key in ("FEELPP_DATADIR", "FEELPP_SIF", "SLURM_JOB_ID"):
        monkeypatch.delenv(key, raising=False)
    monkeypatch.setattr(cli, "_host_profile", lambda: None)
    monkeypatch.setattr(cli.shutil, "which", lambda name: None)
    monkeypatch.setattr(cli, "_probe", lambda args: "")
    return tmp_path


@pytest.mark.parametrize("release", list(cli.RELEASES))
def test_catalog_and_examples(release: str, capsys: pytest.CaptureFixture[str]) -> None:
    """Tie the exported snapshot to the image matrix and the real global CFG directory."""
    assert cli.main(["catalog", "--release", release]) == 0
    data = json.loads(capsys.readouterr().out)
    assert data == cli.catalog(release)
    assert data["release"] == f"v{release}"
    assert cli.main(["--release", release, "list"]) == 0
    assert capsys.readouterr().out.splitlines() == [
        f"fpp --release {release} run {key}" for key in data["examples"]
    ]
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
    assert len({case["directory"] for case in data["examples"].values()}) == len(data["examples"])
    for case in data["examples"].values():
        if archive := case.get("input_archive"):
            assert case["config"].startswith("toolboxes/modules/")
            assert Path(case["config"]).name in archive["files"]
            assert archive["bytes"] > 0
            assert len(bytes.fromhex(archive["sha256"])) == 32
            assert all(len(bytes.fromhex(digest)) == 32 for digest in archive["files"].values())
            continue
        cfg = repo / case["config"].split("/testcases/")[1]
        assert cli._cfg_directory(cfg) == case["directory"]
        model = cfg.relative_to(repo / "toolboxes").parts[0]
        assert case["program"] == f"feelpp_toolbox_{model}"
        assert case["packages"] == [f"feelpp-toolboxes-{model}", "feelpp-toolboxes-data"]


def test_explicit_release_is_local_to_one_command(
    isolated: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    """Keep the original default and reject attempts to load arbitrary release metadata."""
    monkeypatch.setattr(cli, "_module_paths", lambda _: pytest.fail("unverified module"))
    assert cli.main(["--release=v0.112.1", "info"]) == 0
    assert "Feel++ v0.112.1" in capsys.readouterr().out
    args = ["run", "electric", "quarter-turn", "--release", "0.112.1", "--dry-run"]
    with pytest.raises(SystemExit, match="2"):
        cli.main([*args, "--runtime", "native"])
    with pytest.raises(SystemExit, match="2"):
        cli.main([*args, "--profile", "trixie"])
    assert cli.main(["catalog"]) == 0
    assert json.loads(capsys.readouterr().out) == cli.catalog("0.112.0")
    assert cli.main(["list"]) == 0
    assert capsys.readouterr().out.splitlines() == [
        f"fpp run {key}" for key in cli.catalog()["examples"]
    ]
    for bad in ("0.112.2", "../release.json", "https://example.org/manifest.json"):
        with pytest.raises(SystemExit, match="2"):
            cli.main(["catalog", "--release", bad])
        with pytest.raises(ValueError, match="Unknown Feel"):
            cli.catalog(bad)
    with pytest.raises(SystemExit, match="2"):
        cli.main(["--release", "0.112.0", "catalog", "--release", "0.112.1"])


@pytest.mark.parametrize("key", list(cli.catalog()["examples"]))
@pytest.mark.parametrize("runtime", ["native", "docker", "apptainer"])
def test_packaged_command(
    key: str, runtime: str, isolated: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Preview each installed CFG and ensure it keeps its own output path."""
    case = cli.catalog()["examples"][key]
    for profile in case["profiles"]:
        args = ["run", *key.split(), "--runtime", runtime, "--profile", profile, "--dry-run"]
        assert cli.main(args) == 0
        lines = capsys.readouterr().out.splitlines()
        destination = isolated / "feelppdb" / case["directory"]
        assert str(destination) in lines[-2]
        launch = shlex.split(lines[-1])
        program = case["program"]
        if runtime == "native":
            assert launch[0] == f"/usr/bin/{program}"
        else:
            assert program in launch
        if key == "fluid cfd3-start":
            assert "--ts.time-final=0.1" in launch
        elif key == "solid pendulum-3d-start":
            assert "--ts.time-final=0.031" in launch
        else:
            assert not any(arg.startswith("--ts.time-final=") for arg in launch)
        config = case["config"]
        if "input_archive" in case:
            root = destination if runtime == "native" else Path("/results")
            config = str(root / "inputs" / Path(config).name)
            assert "Girder file" in lines[0]
        assert launch[launch.index("--config-file") + 1] == config
        expected = str(destination) if runtime == "native" else "/results"
        assert launch[launch.index("--directory") + 1] == expected
    assert not list(isolated.iterdir())


def test_info_probes_shared_images_once(isolated: Path) -> None:
    """Recheck on each invocation, independently of the number of cases."""
    with mock.patch.object(cli, "_container_status", return_value=("ready", "ready")) as probe:
        assert cli.main(["info"]) == 0
        assert probe.call_count == 1
        assert cli.main(["info"]) == 0
        assert probe.call_count == 2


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
    solver = next(i for i, arg in enumerate(launch) if Path(arg).name == "feelpp_toolbox_solid")
    expected = ["--solid.pc-type=lu"] if runtime == "native" and name == "noble" else []
    assert launch[solver + 1 : -4] == expected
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


@pytest.mark.parametrize("client", ["srun", "sbatch"])
def test_packaged_noble_cantilever_uses_lu(
    isolated: Path, monkeypatch: pytest.MonkeyPatch, client: str
) -> None:
    """Keep the packaged solver override in both the direct and batch Slurm commands."""
    data = cli.catalog()
    cfg = isolated / "cantilever.cfg"
    cfg.write_text("directory=toolboxes/solid/cantilever\n", encoding="utf-8")
    data["examples"]["solid cantilever"]["config"] = str(cfg)
    monkeypatch.setattr(cli, "catalog", lambda: data)
    monkeypatch.setattr(cli, "_host_profile", lambda: "noble")
    monkeypatch.setattr(cli, "_native_ready", lambda *args: True)
    monkeypatch.setattr(cli.shutil, "which", lambda name: name if name == client else None)
    destination = isolated / "another-run" if client == "sbatch" else isolated / DEFAULT
    options = ["--output", str(destination)] if client == "sbatch" else []

    with mock.patch.object(subprocess, "run") as process:
        process.return_value.returncode = 0
        assert cli.main([*RUN, "--slurm", client, *options]) == 0
        process.assert_called_once()
        command = process.call_args.args[0]

    assert command[0] == client
    assert f"--chdir={destination}" in command
    solver = shlex.split(command[-1])[4:] if client == "sbatch" else command[4:]
    assert solver == [
        "/usr/bin/feelpp_toolbox_solid",
        "--solid.pc-type=lu",
        "--config-file",
        str(cfg),
        "--directory",
        str(destination),
    ]


@pytest.mark.parametrize("folder", ["custom results", "parent dir/beam", "beam's", "beam$1"])
def test_native_output_checked_before_submission(
    isolated: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], folder: str
) -> None:
    """Reject paths the native expression compiler cannot read before reserving a case."""
    monkeypatch.setattr(cli, "select", lambda *a, **kw: ("native", "noble", True))
    monkeypatch.setattr(cli.shutil, "which", lambda name: name)
    with mock.patch.object(subprocess, "run") as process:
        for mode in ([], ["--slurm", "sbatch"], ["--dry-run"]):
            with pytest.raises(SystemExit) as exc:
                cli.main([*RUN, "--output", folder, *mode])
            assert exc.value.code == 2
            assert "--output" in capsys.readouterr().err
        process.assert_not_called()
    assert not (isolated / folder).exists()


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


@pytest.fixture
def uncached_docker(isolated: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Provide a working Docker engine without a matching image."""
    monkeypatch.setattr(cli.shutil, "which", {"docker": "/usr/bin/docker"}.get)
    monkeypatch.setattr(cli, "_probe", lambda args: "running" if args[1] == "info" else "")
    return isolated


def test_offline_docker_fallback(
    isolated: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Choose Apptainer when Docker is installed but its daemon cannot be reached."""
    tools = {"docker": "/usr/bin/docker", "apptainer": "/usr/bin/apptainer"}
    monkeypatch.setattr(cli.shutil, "which", tools.get)
    monkeypatch.setattr(cli.sys.stdin, "isatty", lambda: False)
    with mock.patch.object(subprocess, "run") as process:
        assert cli.main(["info"]) == 0
        assert "engine unavailable" in capsys.readouterr().out
        assert cli.main([*RUN, "--dry-run"]) == 0
        preview = capsys.readouterr().out.splitlines()
        assert preview[0].startswith("apptainer pull ")
        assert preview[-1].startswith("apptainer exec ")
        assert cli.main(RUN) == 2
        assert capsys.readouterr().out.splitlines()[-1] == preview[0]
        process.assert_not_called()
    assert not (isolated / DEFAULT).exists()


@pytest.mark.parametrize("options", [[], ["--runtime", "docker"]])
def test_offline_docker_never_prompts(
    isolated: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    options: list[str],
) -> None:
    """An unavailable engine permits explicit previews but cannot pull or reserve output."""
    monkeypatch.setattr(cli.shutil, "which", {"docker": "/usr/bin/docker"}.get)
    monkeypatch.setattr(cli.sys.stdin, "isatty", lambda: True)
    with (
        mock.patch("builtins.input", return_value="no") as prompt,
        mock.patch.object(subprocess, "run") as process,
    ):
        assert cli.main([*RUN, "--runtime", "docker", "--dry-run"]) == 0
        assert "docker run " in capsys.readouterr().out
        with pytest.raises(SystemExit) as exc:
            cli.main([*RUN, *options])
        assert exc.value.code == 2
        error = capsys.readouterr()
        assert "Docker engine" in error.err and "download" not in error.out
        prompt.assert_not_called()
        process.assert_not_called()
    assert not (isolated / DEFAULT).exists()


def test_no_implicit_download_or_overwrite(
    uncached_docker: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Declining setup and existing results must both prevent a launch."""
    monkeypatch.setattr(cli.sys.stdin, "isatty", lambda: False)
    with mock.patch.object(subprocess, "run") as process:
        assert cli.main(RUN) == 2
        monkeypatch.setattr(cli.sys.stdin, "isatty", lambda: True)
        monkeypatch.setattr("builtins.input", lambda question: "no")
        assert cli.main(RUN) == 2
        existing = uncached_docker / DEFAULT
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
    output = "beam-1" if runtime == "native" else "beam's results $1"
    args = [*RUN, "--output", output]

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
    uncached_docker: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Show the pull only after consent, followed by the real container command."""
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


def test_info_never_launches(
    isolated: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Distinguish installed clients from a working engine, image and allocation."""
    data = cli.catalog()
    monkeypatch.setattr(cli, "catalog", lambda: data)
    with mock.patch.object(subprocess, "run") as process:
        assert cli.main(["info"]) == 0
        empty = capsys.readouterr().out
        assert "solver not found" in empty and "no clients found" in empty
        assert not list(isolated.iterdir())
        monkeypatch.setattr(cli.shutil, "which", lambda name: name)
        monkeypatch.setenv("SLURM_JOB_ID", "42")
        monkeypatch.setenv("FEELPP_SIF", "shared.sif")
        assert cli.main(["info"]) == 0
        unavailable = capsys.readouterr().out
        assert "engine unavailable" in unavailable and "unusable image" in unavailable
        assert "srun, sbatch (inside an allocation)" in unavailable
        monkeypatch.setattr(cli, "_host_profile", lambda: "trixie")
        monkeypatch.setattr(cli, "_native_ready", lambda *args: True)
        monkeypatch.setattr(cli, "_probe", lambda args: "available")
        Path("shared.sif").write_bytes(b"test")
        data["profiles"]["noble"]["sif_sha256"] = hashlib.sha256(b"test").hexdigest()
        assert cli.main(["info"]) == 0
        ready = capsys.readouterr().out
        assert "trixie packages" in ready and "noble verified" in ready and "noble cached" in ready
        process.assert_not_called()


@pytest.mark.parametrize("client", ["srun", "sbatch"])
@pytest.mark.parametrize("runtime", ["native", "apptainer"])
def test_slurm_launch(
    isolated: Path, monkeypatch: pytest.MonkeyPatch, client: str, runtime: str
) -> None:
    """Use absolute shared paths and preserve the solver argument vector through Slurm."""
    data = cli.catalog()
    monkeypatch.setattr(cli, "catalog", lambda: data)
    binary = isolated / "local app/bin/feelpp_toolbox_solid"
    binary.parent.mkdir(parents=True)
    binary.touch(mode=0o755)
    suffix = "share/feelpp/data/testcases/toolboxes/solid/cases/cantilever/cantilever.cfg"
    cfg = binary.parent.parent / suffix
    cfg.parent.mkdir(parents=True)
    cfg.write_text("directory=custom/beam\n")
    sif = isolated / "shared image.sif"
    sif.write_bytes(b"verified")
    data["profiles"]["trixie"]["sif_sha256"] = hashlib.sha256(b"verified").hexdigest()
    monkeypatch.setenv("FEELPP_SIF", sif.name)
    tools = {name: name for name in (client, "docker", "apptainer")}
    tools[binary.name] = str(binary)
    monkeypatch.setattr(cli.shutil, "which", tools.get)
    args = [*RUN, "--slurm", client, "--time", "00:05:00", "--partition", "cpu", "--account", "a"]
    if runtime == "native":
        args += ["--runtime", "native"]
        output = isolated / "feelppdb/custom/beam"
    else:
        # With no selected runtime even a cached Docker image is ineligible.
        monkeypatch.setattr(cli, "_probe", lambda args: "cached")
        output = isolated / "beam's results $1"
        args += ["--output", output.name]
    with mock.patch.object(subprocess, "run") as process:
        process.return_value.returncode = 9
        assert cli.main(args) == 9
        process.assert_called_once()
        command = process.call_args.args[0]
    assert output.is_dir()
    assert command[:7] == [
        client,
        "--nodes=1",
        "--ntasks=1",
        "--chdir=" + str(output),
        "--partition=cpu",
        "--account=a",
        "--time=00:05:00",
    ]
    launch = command[7:]
    if client == "sbatch":
        assert launch[0] == "--wrap"
        step = shlex.split(launch[1])
        assert step[:4] == ["exec", "srun", "--nodes=1", "--ntasks=1"]
        launch = step[4:]
    if runtime == "native":
        assert launch == [str(binary), "--config-file", str(cfg), "--directory", str(output)]
    else:
        assert launch[:6] == [
            "apptainer",
            "exec",
            "--cleanenv",
            "--bind",
            str(output) + ":/results",
            str(sif),
        ]
        assert launch[-2:] == ["--directory", "/results"]


def test_slurm_preflight(
    isolated: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """An offline preview must not reserve output, submit jobs or accept Docker."""
    with mock.patch.object(subprocess, "run") as process:
        assert cli.main([*RUN, "--slurm", "--dry-run"]) == 0
        preview = capsys.readouterr().out.splitlines()
        assert preview[0].startswith("apptainer pull ") and preview[-1].startswith("srun ")
        for flags in [
            ["--slurm", "sbatch", "--runtime", "apptainer"],
            ["--runtime", "docker", "--slurm", "--dry-run"],
            ["--account", "missing-scheduler"],
        ]:
            with pytest.raises(SystemExit) as exc:
                cli.main([*RUN, *flags])
            assert exc.value.code == 2
        monkeypatch.setattr(cli.shutil, "which", lambda name: name)
        monkeypatch.setenv("FEELPP_SIF", "untrusted.sif")
        Path("untrusted.sif").write_bytes(b"bad")
        with pytest.raises(SystemExit):
            cli.main([*RUN, "--slurm", "--dry-run", "--runtime", "apptainer"])
        process.assert_not_called()
    assert not (isolated / "feelppdb").exists()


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
    custom = isolated / ("another-run" if runtime == "native" else "another run")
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
def test_concurrent_writer(
    uncached_docker: Path, monkeypatch: pytest.MonkeyPatch, override: bool
) -> None:
    """A writer appearing during the pull wins the directory and prevents docker run."""
    output = uncached_docker / ("other run" if override else DEFAULT)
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
