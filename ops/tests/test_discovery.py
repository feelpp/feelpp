# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
#
# SPDX-FileCopyrightText: 2026 University of Strasbourg
#
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Check discovery and saved selections through the public fpp command."""

from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path
from unittest.mock import patch

import pytest
from feelpp.simulate import cli

PENDULUM = "toolboxes/modules/csm/examples/pendulum2D/pendulum2D.cfg"
KEY = "toolbox:pendulum2D/pendulum2D.cfg"
BEAM = "toolboxes/solid/cases/cantilever/cantilever.cfg"


@pytest.fixture
def root(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Isolate checkout detection, saved records, network clients and installed cases."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path / "data"))
    monkeypatch.setenv("FEELPP_DATADIR", str(tmp_path / "installed"))
    monkeypatch.setenv("PATH", "")
    return tmp_path


def _write(path: Path, content: str = "directory=sample\n") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path


def test_scan_retains_solver_release(root: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """A copied command must resolve to the release used for discovery."""
    _write(root / "solver/toolboxes/electric/cases/quarter-turn/2d.cfg")
    args = ["electric", "scan", "--feelpp", "solver", "--json"]
    with patch.object(cli._discovery, "scan", wraps=cli._discovery.scan) as scan:
        assert cli.main(["--release", "0.112.1", *args]) == 0
        assert scan.call_args.kwargs["commit"] == "748ec5d5b4c4d20217c50238d4410c7f3337b080"
    (row,) = json.loads(capsys.readouterr().out)
    assert row["commands"] == ["fpp --release 0.112.1 run electric quarter-turn"]


def test_list_and_scan_are_read_only(root: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Keep runnable commands separate from candidates, diagnostics and archive copies."""
    _write(root / "solver" / BEAM)
    _write(root / "solver/toolboxes/solid/cases/point-force/point_force.cfg")
    _write(root / "manual" / PENDULUM)
    _write(root / "manual/toolboxes/modules/csm/examples/other/pendulum2D.cfg")
    _write(root / "manual/cases-old/modules/csm/examples/old.cfg")
    _write(root / "manual/toolboxes/modules/cfd/examples/other.cfg")
    with patch("subprocess.check_output", side_effect=AssertionError):
        for command in (["list", "solid"], ["solid", "list", "--all"]):
            assert cli.main(command) == 0
            commands = capsys.readouterr().out.splitlines()
            assert len(commands) == 19
            assert "fpp run solid cantilever" in commands
            assert "fpp run solid le1" in commands
            assert "fpp run solid pendulum-2d" in commands
            assert all(line.startswith("fpp run solid ") for line in commands)
        args = ["--feelpp", "solver/toolboxes", "--toolbox", "manual", "--json"]
        assert cli.main(["solid", "scan", *args]) == 0
        rows = json.loads(capsys.readouterr().out)
        assert cli.main(["scan", "solid", *args]) == 0
        assert rows == json.loads(capsys.readouterr().out)
    assert {row["key"]: row["status"] for row in rows} == {
        "feelpp:cases/cantilever/cantilever.cfg": "catalog-path",
        "feelpp:cases/point-force/point_force.cfg": "diagnostic",
        KEY: "catalog-path",
        "toolbox:other/pendulum2D.cfg": "candidate",
    }
    matches = {row["key"]: row["commands"] for row in rows}
    assert matches[KEY] == ["fpp run solid pendulum-2d"]
    assert matches["toolbox:other/pendulum2D.cfg"] == []
    assert matches["feelpp:cases/point-force/point_force.cfg"] == []
    assert not (root / "data").exists()
    assert not (root / "feelppdb").exists()


def test_save_and_refresh(root: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Detect an edited sibling JSON and update only after another explicit selection."""
    cfg = _write(root / PENDULUM)
    model = _write(cfg.with_suffix(".json"), "{}")
    args = ["solid", "scan", "--json"]
    for selector in ("pendulum2D", KEY):
        assert cli.main([*args, "--add", selector]) == 0
        result = capsys.readouterr()
        assert "Saved" in result.err
        saved = json.loads(result.out)[0]
        assert saved["index"] == "saved"
    _write(model, '{"materials": {}}')
    assert cli.main(args) == 0
    current = json.loads(capsys.readouterr().out)[0]
    assert current["index"] == "changed"
    assert current["fingerprint"] != saved["fingerprint"]
    assert cli.main([*args, "--add", KEY]) == 0
    assert json.loads(capsys.readouterr().out)[0]["index"] == "saved"
    assert len(list((root / "data").rglob("*.json"))) == 1

    cfg.unlink()
    assert cli.main(["list", "solid", "--all"]) == 0
    assert capsys.readouterr().out.count(KEY) == 1
    assert cli.main(["list", "fluid", "--all"]) == 0
    assert KEY not in capsys.readouterr().out
    assert cli.main(["list"]) == 0
    assert KEY not in capsys.readouterr().out
    assert cli.main(["catalog"]) == 0
    assert json.loads(capsys.readouterr().out) == cli.catalog()
    with pytest.raises(SystemExit, match="2"):
        cli.main(["run", "solid", "pendulum2D", "--dry-run"])
    assert "Unknown example" in capsys.readouterr().err
    assert not (root / "feelppdb").exists()


def test_ambiguous_stems(root: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Allow duplicate stems across sources only when selected by the full key."""
    _write(root / "solver/toolboxes/solid/cases/unit/pendulum2D.cfg")
    _write(root / "manual" / PENDULUM)
    args = ["scan", "solid", "--feelpp", "solver", "--toolbox", "manual", "--add"]
    for selector in ("pendulum2D", "unknown", "../escape"):
        with pytest.raises(SystemExit, match="2"):
            cli.main([*args, selector])
        assert "exactly one" in capsys.readouterr().err
        assert not (root / "data").exists()
    assert cli.main([*args, KEY]) == 0
    assert "toolbox:pendulum2D/pendulum2D.cfg  [saved]" in capsys.readouterr().out


def test_failed_refresh_leaves_the_previous_snapshot(root: Path) -> None:
    """A failed replacement must keep the original file and clean up its temporary file."""
    cfg = _write(root / PENDULUM)
    args = ["scan", "solid", "--add", KEY]
    assert cli.main(args) == 0
    (record,) = (root / "data").rglob("*.json")
    original = record.read_bytes()
    _write(cfg, "directory=changed")
    with (
        patch.object(Path, "replace", side_effect=OSError("cannot replace")),
        pytest.raises(SystemExit, match="2"),
    ):
        cli.main(args)
    assert record.read_bytes() == original
    assert list(record.parent.iterdir()) == [record]


@pytest.mark.parametrize(
    ("model", "cfg"),
    [
        ("fluid", "toolboxes/modules/cfd/examples/channel/test.cfg"),
        ("cfpdes", "toolboxes/coefficientformpdes/cases/adr/test.cfg"),
        ("fsi", "toolboxes/fsi/cases/coupled/test.cfg"),
    ],
)
def test_current_layout(
    root: Path,
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
    model: str,
    cfg: str,
) -> None:
    """Find nested inputs, including toolboxes without runnable commands, skipping links."""
    file = _write(root / cfg)
    outside = _write(root / "other/unrelated.cfg")
    (file.parent / "linked.cfg").symlink_to(outside)
    (file.parent / "linked").symlink_to(outside.parent, target_is_directory=True)
    monkeypatch.chdir(file.parent)
    assert cli.main(["scan", model, "--json"]) == 0
    assert [row["cfg"] for row in json.loads(capsys.readouterr().out)] == [cfg]


def test_installed_cases(root: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Use installed data outside a checkout, without requiring the solver."""
    _write(root / "installed/testcases" / BEAM)
    assert cli.main(["solid", "scan"]) == 0
    assert "feelpp:cases/cantilever/cantilever.cfg" in capsys.readouterr().out


def _tree(cfg: str) -> bytes:
    content = b"directory=sample\n"
    digest = hashlib.sha1(f"blob {len(content)}\0".encode() + content, usedforsecurity=False)
    entry = {"path": cfg, "mode": "100644", "sha": digest.hexdigest()}
    link = {**entry, "mode": "120000", "path": cfg.replace(".cfg", "-link.cfg")}
    return json.dumps({"tree": [entry, link], "truncated": False}).encode()


def test_online_snapshots(root: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """The same Git objects should produce the same fingerprints in both modes."""
    _write(root / "solver" / BEAM)
    _write(root / "manual" / PENDULUM)
    args = ["scan", "solid", "--json"]
    assert cli.main([*args, "--feelpp", "solver", "--toolbox", "manual"]) == 0
    local = json.loads(capsys.readouterr().out)
    with patch("subprocess.check_output", side_effect=[_tree(BEAM), _tree(PENDULUM)]) as gh:
        assert cli.main([*args, "--online", "--add", KEY]) == 0
    remote = json.loads(capsys.readouterr().out)
    assert [row["cfg"] for row in remote] == [BEAM, PENDULUM]
    assert remote[0]["origin"] == cli.catalog()["commit"]
    for call, row, expected in zip(gh.call_args_list, remote, local, strict=True):
        assert row["fingerprint"] == expected["fingerprint"]
        repo, commit = row["repo"], row["origin"]
        assert len(commit) == 40 and int(commit, 16)
        assert call.args[0] == [
            "gh",
            "api",
            "--hostname",
            "github.com",
            f"repos/feelpp/{repo}/git/trees/{commit}?recursive=1",
        ]
    assert cli.main(["list", "--all"]) == 0
    assert remote[1]["origin"] in capsys.readouterr().out


@pytest.mark.parametrize(
    "failure",
    [
        b'{"tree": [], "truncated": true}',
        b'{"tree": []}',
        b'{"truncated": false, "tree": [{"mode": "100644"}]}',
        FileNotFoundError(),
        subprocess.CalledProcessError(1, ["gh"], stderr=b"private message"),
        subprocess.TimeoutExpired(["gh"], 30),
    ],
)
def test_incomplete_online_scan(
    root: Path, capsys: pytest.CaptureFixture[str], failure: bytes | Exception
) -> None:
    """Fail the whole selection if the second source fails, without disclosing stderr."""
    with (
        patch("subprocess.check_output", side_effect=[_tree(BEAM), failure]),
        pytest.raises(SystemExit, match="2"),
    ):
        cli.main(["solid", "scan", "--online", "--add", "cantilever"])
    result = capsys.readouterr()
    assert not result.out and "private message" not in result.err
    assert not (root / "data").exists()


@pytest.mark.parametrize(
    "args",
    [
        ["scan", "../solid"],
        ["scan", "solid", "--feelpp", "absent"],
        ["scan", "solid", "--online", "--toolbox", "."],
        ["scan", "solid", "--a", "sample"],
        ["scan", "solid"],
    ],
)
def test_invalid_source(root: Path, args: list[str]) -> None:
    """Reject missing, mixed and invalid sources before network or disk writes."""
    with (
        patch("subprocess.check_output", side_effect=AssertionError),
        pytest.raises(SystemExit, match="2"),
    ):
        cli.main(args)
    assert not list(root.iterdir())
