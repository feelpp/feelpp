from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess
from unittest import mock

import pytest

from feelpp.simulate import cli


RUN = ["run", "solid", "cantilever"]


@pytest.fixture
def isolated(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cli, "_host_profile", lambda: None)
    monkeypatch.setattr(cli.shutil, "which", lambda name: None)
    monkeypatch.setattr(cli, "_probe", lambda args: "")
    return tmp_path


def test_catalog_and_examples(capsys):
    assert cli.main(["catalog"]) == 0
    data = json.loads(capsys.readouterr().out)
    assert data == cli.catalog()
    assert cli.main(["list"]) == 0
    assert "fpp run solid cantilever" in capsys.readouterr().out
    repo = Path(__file__).resolve().parents[2]
    targets = json.loads((repo / ".github/plan-ci.json").read_text())["profiles"]["images"]["catalog"]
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
    assert (repo / case["config"].split("/testcases/")[1]).is_file()


@pytest.mark.parametrize("runtime", ["docker", "apptainer", "native"])
@pytest.mark.parametrize("name", ["noble", "resolute", "trixie"])
def test_dry_run(isolated, runtime, name, capsys):
    with mock.patch.object(subprocess, "run") as process:
        assert cli.main([*RUN, "--dry-run", "--profile", name, "--runtime", runtime]) == 0
        process.assert_not_called()
    assert not (isolated / "results").exists()
    text = capsys.readouterr().out
    profile = cli.catalog()["profiles"][name]
    assert "feelpp_toolbox_solid" in text
    assert "cantilever.cfg" in text
    if runtime == "docker":
        assert "@" + profile["digest"] in text and "--pull=never" in text
    elif runtime == "apptainer":
        assert "oras://" in text and profile["sif_tag"] in text
    else:
        assert "feelpp-toolboxes-data=" + profile["package"] in text


def test_ready_native_precedes_containers(isolated, monkeypatch):
    monkeypatch.setattr(cli, "_host_profile", lambda: "trixie")
    monkeypatch.setattr(cli, "_native_ready", lambda *args: True)
    monkeypatch.setattr(cli.shutil, "which", lambda name: name)
    with mock.patch.object(subprocess, "run") as process:
        process.return_value.returncode = 7
        assert cli.main(RUN) == 7
        assert process.call_args.args[0][0] == "/usr/bin/feelpp_toolbox_solid"
        assert process.call_args.args[0][-1] == str(isolated / "results/cantilever")


def test_no_implicit_download_or_overwrite(isolated, monkeypatch):
    monkeypatch.setattr(cli.shutil, "which", lambda name: name)
    monkeypatch.setattr(cli.sys.stdin, "isatty", lambda: False)
    with mock.patch.object(subprocess, "run") as process:
        assert cli.main(RUN) == 2
        monkeypatch.setattr(cli.sys.stdin, "isatty", lambda: True)
        monkeypatch.setattr("builtins.input", lambda question: "no")
        assert cli.main(RUN) == 2
        existing = isolated / "results/cantilever"
        existing.mkdir(parents=True)
        (existing / "result").write_text("keep")
        with pytest.raises(SystemExit):
            cli.main(RUN)
        assert (existing / "result").read_text() == "keep"
        process.assert_not_called()


def test_cached_image_and_quoted_path(isolated, monkeypatch):
    work = isolated / "a folder with spaces"
    work.mkdir()
    monkeypatch.chdir(work)
    monkeypatch.setattr(cli.shutil, "which", lambda name: name)
    monkeypatch.setattr(cli, "_probe", lambda args: "cached")
    with mock.patch.object(subprocess, "run") as process:
        process.return_value.returncode = 0
        assert cli.main(RUN) == 0
        assert process.call_count == 1
        args = process.call_args.args[0]
        assert args[:2] == ["docker", "run"]
        assert str(work / "results/cantilever") + ":/results" in args


def test_verify_sif_before_execution(isolated, monkeypatch):
    profile = dict(cli.catalog()["profiles"]["noble"])
    Path(profile["sif"]).write_bytes(b"test")
    monkeypatch.setattr(cli.shutil, "which", lambda name: name)
    with mock.patch.object(subprocess, "run") as process:
        with pytest.raises(SystemExit):
            cli.main(RUN)
        process.assert_not_called()
    profile["sif_sha256"] = hashlib.sha256(b"test").hexdigest()
    cli._verify_sif(profile)


@pytest.mark.parametrize("args", [["--profile", "mpich"], ["--profile", "openmpi5"]])
def test_unavailable_profile(isolated, args):
    with pytest.raises(SystemExit):
        cli.main([*RUN, *args])


def test_unknown_case(isolated):
    with pytest.raises(SystemExit):
        cli.main(["run", "solid", "../other"])
