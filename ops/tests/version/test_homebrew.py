# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 Université de Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Exercise local Homebrew preparation and the release boundary without a remote."""

from __future__ import annotations

import hashlib
import io
import json
import subprocess
import tarfile
from dataclasses import replace
from pathlib import Path
from unittest.mock import Mock

import pytest
from feelpp.ops.version import cli, homebrew, release
from feelpp.ops.version.cli import main
from feelpp.ops.version.models import ReleasePlan, SemanticVersion
from feelpp.ops.version.release_notes import InstallationNotes, SpackRecipe
from feelpp.ops.version.repository import VersionRepository

from ops.tests.version.support import VersionRepoMixin

_TREE = "a" * 40
_VERSION = SemanticVersion.parse("1.2.3")
_ARCHIVE = "feelpp-1.2.3.tar.gz"
_FORMULA = Path("Formula/feelpp.rb")
_TEMPLATE = (
    "class Feelpp < Formula\n"
    '  url "https://github.com/feelpp/feelpp/releases/download/v1.2.2/feelpp-1.2.2.tar.gz"\n'
    f'  sha256 "{"0" * 64}"\n'
    '  depends_on "open-mpi"\n'
    "end\n"
)


def _write_archive(output: Path, *, manifest_only: bool = False) -> None:
    """Build a checksummed fixture with the core layout and explicit dependency pins."""
    output.mkdir(parents=True, exist_ok=True)
    archive = output / _ARCHIVE
    modules = (
        "boost/hana",
        "bvh",
        "cpr",
        "indicators",
        "kwsys",
        "nanoflann",
        "napp",
        "range-v3",
        "spdlog",
        "tabulate",
    )
    pins = [f"{_TREE}  ."] + [f"{'b' * 40}  feelpp/contrib/{name}" for name in modules]
    files = {"SOURCE_REVISIONS": "\n".join(pins) + "\n"}
    if not manifest_only:
        for path in (
            "CMakeLists.txt",
            "feelpp-core.cmake",
            "feelpp/feel/feelcore/git.cpp",
            "feelpp/contrib/napp/LICENSE",
            *(f"feelpp/contrib/{name}/CMakeLists.txt" for name in modules),
        ):
            files[path] = "fixture\n"
    with tarfile.open(archive, "w:gz") as source:
        for path, content in files.items():
            payload = content.encode()
            info = tarfile.TarInfo(f"feelpp-1.2.3/{path}")
            info.size = len(payload)
            source.addfile(info, io.BytesIO(payload))
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    (output / (_ARCHIVE + ".sha256")).write_text(f"{digest}  {_ARCHIVE}\n")


def _export(repo: Path, output: Path, ref: str) -> None:
    """Stand in for CPack after the caller has selected the tree."""
    assert ref == _TREE
    _write_archive(output)


@pytest.fixture
def formula_checkout(tmp_path: Path) -> Path:
    """Provide an isolated copy of the stable formula."""
    directory = tmp_path / "tap"
    formula = directory / _FORMULA
    formula.parent.mkdir(parents=True)
    formula.write_text(_TEMPLATE)
    return directory


@pytest.fixture
def tap(formula_checkout: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Use a fixed upstream tree and a local archive fixture."""
    monkeypatch.setattr(homebrew, "_bumped_tree", Mock(return_value=_TREE))
    monkeypatch.setattr(homebrew, "_export", _export)
    return formula_checkout


@pytest.fixture
def preview(tmp_path: Path, tap: Path) -> Path:
    """Return a tap pointing at the tested archive."""
    homebrew.update_formula(tmp_path, tap, _VERSION, (), work_tree=tmp_path, dry_run=False)
    return tap


def test_bump_updates_all_files(
    tmp_path: Path, tap: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """The normal bump command updates the version files and tap as one operation."""
    repo = VersionRepoMixin().make_repo(str(tmp_path))
    monkeypatch.setenv("FEELPP_HOMEBREW_TAP", str(tap))
    before = {p: p.read_bytes() for p in VersionRepository(repo)._mutable_paths()}
    args = ["--repo-root", str(repo), "bump", "1.2.3"]
    assert main([*args, "--dry-run"]) == 0
    dry = json.loads(capsys.readouterr().out)
    assert dry["homebrew"]["tree"] == _TREE
    assert all(p.read_bytes() == data for p, data in before.items())
    assert (tap / _FORMULA).read_text() == _TEMPLATE
    assert not (repo / "build").exists()
    assert dry["repo_root"] == str(repo)
    assert dry["cmake_versions"][0]["path"] == str(repo / "feelpp.version.cmake")
    assert dry["homebrew"]["formula"] == str(tap / _FORMULA)

    assert main(args) == 0
    state = json.loads(capsys.readouterr().out)
    assert all(state["consistency"].values())
    assert state["cmake_versions"][0]["version"] == "1.2.3"
    archive, checksum, digest = homebrew.check_homebrew(repo, tap, _VERSION, _TREE)
    assert state["homebrew"]["archive"] == str(archive)
    assert state["homebrew"]["sha256"] == digest
    assert (
        checksum.read_text() == f"{hashlib.sha256(archive.read_bytes()).hexdigest()}  {_ARCHIVE}\n"
    )
    expected = _TEMPLATE.replace("1.2.2", "1.2.3").replace("0" * 64, digest)
    assert (tap / _FORMULA).read_text() == expected
    assert set(homebrew._bumped_tree.call_args.args[1]) == set(before)


def test_git_receives_private_version_files(
    tmp_path: Path, formula_checkout: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The tree used for the archive must contain exactly the proposed version edits."""
    repo = VersionRepoMixin().make_repo(str(tmp_path))
    repository = VersionRepository(repo)
    before = {p: p.read_bytes() for p in repository._mutable_paths()}
    proposed: dict[Path, bytes] = {}

    def inspect_git(command: list[str], *, cwd: Path, env_overrides: dict[str, str]) -> None:
        assert cwd == repo
        assert not Path(env_overrides["GIT_INDEX_FILE"]).is_relative_to(repo)
        if command[:3] == ["git", "add", "--"]:
            private = Path(env_overrides["GIT_WORK_TREE"])
            assert private != repo
            assert all(p.read_bytes() == data for p, data in before.items())
            for name in command[3:]:
                proposed[repo / name] = (private / name).read_bytes()

    monkeypatch.setattr(homebrew, "run_checked", inspect_git)
    monkeypatch.setattr(homebrew, "run_capture", Mock(return_value=_TREE))
    monkeypatch.setattr(homebrew, "_export", _export)
    repository.bump_upstream(_VERSION, tap=formula_checkout)
    assert proposed != before
    assert proposed == {p: p.read_bytes() for p in before}


@pytest.mark.parametrize("scenario", ["dry-run", "failed-export", "changed-input"])
def test_edits_during_bump_survive(
    tmp_path: Path, tap: Path, monkeypatch: pytest.MonkeyPatch, scenario: str
) -> None:
    """The exporter sees an untouched checkout and a late edit survives every exit."""
    repo = VersionRepoMixin().make_repo(str(tmp_path))
    before = {p: p.read_bytes() for p in VersionRepository(repo)._mutable_paths()}
    edited = repo / "CITATION.cff"
    saved = before[edited] + b"# Saved during the build\n"
    observed = {}

    def edit(root: Path, output: Path, tree: str) -> None:
        observed.update({p: p.read_bytes() for p in before})
        edited.write_bytes(saved)
        if scenario == "failed-export":
            raise subprocess.CalledProcessError(1, ["source"])
        _export(root, output, tree)

    monkeypatch.setattr(homebrew, "_export", edit)
    args = ["--repo-root", str(repo), "bump", "1.2.3", "--tap", str(tap)]
    if scenario == "dry-run":
        args.append("--dry-run")
    result = main(args)
    assert edited.read_bytes() == saved
    assert observed == before
    assert result == (0 if scenario == "dry-run" else 1)
    assert all(p.read_bytes() == data for p, data in before.items() if p != edited)
    assert (tap / _FORMULA).read_text() == _TEMPLATE


def test_failed_export_leaves_upstream_unchanged(
    tmp_path: Path, tap: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A missing submodule leaves both checkouts available for retry."""
    repo = VersionRepoMixin().make_repo(str(tmp_path))
    before = {p: p.read_bytes() for p in VersionRepository(repo)._mutable_paths()}
    monkeypatch.setattr(
        homebrew, "_export", Mock(side_effect=subprocess.CalledProcessError(1, ["source"]))
    )
    assert main(["--repo-root", str(repo), "bump", "1.2.3", "--tap", str(tap)]) == 1
    assert all(p.read_bytes() == data for p, data in before.items())
    assert (tap / _FORMULA).read_text() == _TEMPLATE


def test_failed_formula_write_preserves_late_edits(
    tmp_path: Path, tap: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Undo a partial bump without overwriting an edit to an already updated file."""
    repo = VersionRepoMixin().make_repo(str(tmp_path))
    repository = VersionRepository(repo)
    before = {p: p.read_bytes() for p in repository._mutable_paths()}
    edited = repo / "CITATION.cff"
    saved = before[edited] + b"# Saved before the formula write\n"
    replace_file = Path.replace

    def fail_formula_write(source: Path, target: Path) -> Path:
        if target == tap / _FORMULA:
            assert edited.read_bytes() != before[edited]
            edited.write_bytes(saved)
            raise OSError("Cannot replace formula")
        return replace_file(source, target)

    monkeypatch.setattr(Path, "replace", fail_formula_write)
    with pytest.raises(RuntimeError, match="Cannot replace formula"):
        repository.bump_upstream(_VERSION, tap=tap)
    assert edited.read_bytes() == saved
    assert all(p.read_bytes() == data for p, data in before.items() if p != edited)
    assert (tap / _FORMULA).read_text() == _TEMPLATE


def test_prerelease_skips_configured_tap(
    tmp_path: Path, tap: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A configured stable formula must not follow prereleases."""
    repo = VersionRepoMixin().make_repo(str(tmp_path))
    monkeypatch.setenv("FEELPP_HOMEBREW_TAP", str(tap))
    assert main(["--repo-root", str(repo), "bump", "1.2.3-rc.1"]) == 0
    assert (tap / _FORMULA).read_text() == _TEMPLATE
    homebrew._bumped_tree.assert_not_called()


@pytest.mark.parametrize("field", ["version", "revision", "resource", "bottle", "sha256", "url"])
def test_ambiguous_formula_is_rejected(tmp_path: Path, tap: Path, field: str) -> None:
    """Do not carry over a legacy version, resource, bottle or extra source."""
    (tap / _FORMULA).write_text(_TEMPLATE + f"  {field} do\n")
    with pytest.raises(ValueError, match="single release archive"):
        homebrew.update_formula(tmp_path, tap, _VERSION, (), work_tree=tmp_path, dry_run=False)


def test_release_uses_same_tap_and_allows_override(
    tmp_path: Path, tap: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Release uses the configured checkout unless a specific path takes priority."""
    factory = Mock()
    factory.return_value.execute_release.return_value.as_dict.return_value = {}
    monkeypatch.setattr(cli, "ReleaseService", factory)
    monkeypatch.setenv("FEELPP_HOMEBREW_TAP", str(tap))
    execute = factory.return_value.execute_release
    args = ["release", "1.2.3", "--dry-run"]
    assert main(args) == 0
    assert execute.call_args.kwargs["tap"] == tap
    assert main([*args, "--tap", str(tmp_path)]) == 0
    assert execute.call_args.kwargs["tap"] == tmp_path
    assert main(["release", "1.2.3-1", "--dry-run"]) == 0
    assert execute.call_args.kwargs["tap"] is None


def test_formula_change_during_export(
    tmp_path: Path, tap: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Preserve edits made by a maintainer during the source build."""

    def edit(repo: Path, output: Path, tree: str) -> None:
        _export(repo, output, tree)
        (tap / _FORMULA).write_text(_TEMPLATE + "# Local change\n")

    monkeypatch.setattr(homebrew, "_export", edit)
    repo = VersionRepoMixin().make_repo(str(tmp_path))
    before = {p: p.read_bytes() for p in VersionRepository(repo)._mutable_paths()}
    with pytest.raises(RuntimeError, match="changed during export"):
        VersionRepository(repo).bump_upstream(_VERSION, tap=tap)
    assert all(p.read_bytes() == data for p, data in before.items())
    assert (tap / _FORMULA).read_text().endswith("# Local change\n")


def test_bump_rejects_checksummed_manifest_without_sources(tmp_path: Path, tap: Path) -> None:
    """A cache hit with a valid digest and tree still needs all core sources."""
    repo = VersionRepoMixin().make_repo(str(tmp_path))
    _write_archive(repo / "build/releases/v1.2.3" / _TREE, manifest_only=True)
    before = {p: p.read_bytes() for p in VersionRepository(repo)._mutable_paths()}
    with pytest.raises(ValueError, match="Missing core sources"):
        VersionRepository(repo).bump_upstream(_VERSION, tap=tap)
    assert all(p.read_bytes() == data for p, data in before.items())
    assert (tap / _FORMULA).read_text() == _TEMPLATE


@pytest.mark.parametrize("change", ["archive", "checksum", "formula", "tree"])
def test_stale_preview_is_rejected(tmp_path: Path, preview: Path, change: str) -> None:
    """The release must bind the checksum, archive, formula and exact Git tree."""
    directory = tmp_path / "build/releases/v1.2.3" / _TREE
    tree = _TREE
    if change == "archive":
        (directory / _ARCHIVE).write_bytes(b"corrupt")
    elif change == "checksum":
        (directory / (_ARCHIVE + ".sha256")).write_text("wrong\n")
    elif change == "formula":
        (preview / _FORMULA).write_text(_TEMPLATE)
    else:
        tree = "b" * 40
        directory.rename(directory.with_name(tree))
    with pytest.raises(ValueError):
        homebrew.check_homebrew(tmp_path, preview, _VERSION, tree)


@pytest.fixture
def service(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> release.ReleaseService:
    """Replace remote release checks and every Git or GitHub side effect."""
    installation = InstallationNotes(
        packaging="## Packaging",
        spack=(SpackRecipe("Linux", "openmpi5", "linux-preset", "spack.yaml"),),
        containers="## Containers",
    )
    plan = ReleasePlan(
        requested_version="1.2.3",
        release_kind="upstream",
        tag="v1.2.3",
        title="v1.2.3",
        previous_tag="v1.2.2",
        repo_slug="feelpp/feelpp",
        branch="develop",
        channel="testing",
        head_sha="c" * 40,
        prerelease=False,
        package_notes=installation.render(),
        installation=installation,
        generated_notes_preview="## What's Changed",
        publication_notes="## Recent Publications using Feel++",
        package_checks=(),
        container_checks=(),
        dry_run=False,
    )
    service = release.ReleaseService(tmp_path)
    monkeypatch.setattr(service, "prepare_release", Mock(return_value=plan))
    monkeypatch.setattr(service, "_git_capture", Mock(return_value=_TREE))
    monkeypatch.setattr(service.repository, "sync_metadata", Mock())
    monkeypatch.setattr(service, "_metadata_paths_changed", Mock(return_value=False))
    monkeypatch.setattr(release, "run_checked", Mock())
    return service


def test_release_preview_lists_both_assets(service: release.ReleaseService, preview: Path) -> None:
    """Dry runs describe the verified assets without tagging or publishing."""
    plan = service.execute_release("1.2.3", tap=preview, dry_run=True)
    archive = service.repo_root / "build/releases/v1.2.3" / _TREE / _ARCHIVE
    assert hashlib.sha256(archive.read_bytes()).hexdigest() in plan.package_notes
    assert f"`{_ARCHIVE}`" in plan.package_notes
    assert f"`{_ARCHIVE}.sha256`" in plan.package_notes
    expected = [
        "## Packaging",
        "## Recipes",
        "### Homebrew",
        "### Spack",
        "## Containers",
        "## What's Changed",
        "## Recent Publications using Feel++",
    ]
    assert [line for line in plan.release_notes.splitlines() if line.startswith("#")] == expected
    assert "[Recipes](#recipes) · Homebrew and Spack | macOS and Linux" in plan.release_notes
    assert "once the tap lists 1.2.3" in plan.release_notes
    assert "brew test feelpp/tap/feelpp" in plan.release_notes
    assert f"/releases/download/v1.2.3/{_ARCHIVE}.sha256)" in plan.release_notes
    assert plan.as_dict()["release_notes"] == plan.release_notes
    service.repository.sync_metadata.assert_not_called()
    release.run_checked.assert_not_called()


def test_tap_check_preserves_existing_package_markdown(
    service: release.ReleaseService, preview: Path
) -> None:
    """A plan created from Markdown alone can still include the verified core archive."""
    guide = "## Packaging\n\nCustom installation instructions."
    service.prepare_release.return_value = replace(
        service.prepare_release.return_value, package_notes=guide, installation=None
    )

    plan = service.execute_release("1.2.3", tap=preview, dry_run=True)

    assert plan.package_notes.count(guide) == 1
    assert plan.package_notes.index(guide) < plan.package_notes.index("### Homebrew")
    assert f"`{_ARCHIVE}`" in plan.release_notes
    release.run_checked.assert_not_called()


def test_release_rejects_incomplete_pair(service: release.ReleaseService, preview: Path) -> None:
    """Reject missing sources even if the cached digest, tree and tap agree."""
    directory = service.repo_root / "build/releases/v1.2.3" / _TREE
    _write_archive(directory, manifest_only=True)
    digest = hashlib.sha256((directory / _ARCHIVE).read_bytes()).hexdigest()
    (preview / _FORMULA).write_text(_TEMPLATE.replace("1.2.2", "1.2.3").replace("0" * 64, digest))
    with pytest.raises(ValueError, match="Missing core sources"):
        service.execute_release("1.2.3", tap=preview)
    service.repository.sync_metadata.assert_not_called()
    release.run_checked.assert_not_called()


@pytest.mark.parametrize("upload_fails", [False, True])
def test_upload_uses_verified_bytes(
    service: release.ReleaseService, preview: Path, upload_fails: bool
) -> None:
    """Replacing both originals after verification cannot change either upload."""
    plan = service.prepare_release.return_value
    expected_notes = service.execute_release("1.2.3", tap=preview, dry_run=True).release_notes
    service._git_capture.side_effect = [_TREE, plan.head_sha]
    directory = service.repo_root / "build/releases/v1.2.3" / _TREE
    pair = {p.name: p.read_bytes() for p in directory.iterdir()}
    uploaded = []

    def change_originals(**kwargs: object) -> None:
        for name in pair:
            (directory / name).write_bytes(b"replaced after verification")

    def intercept(command: list[str], *, cwd: Path) -> None:
        if command[0] != "gh":
            return
        assert command[:4] == ["gh", "release", "create", "v1.2.3"]
        paths = [Path(arg) for arg in command[command.index("--notes-file") + 2 :]]
        assert [p.name for p in paths] == [_ARCHIVE, _ARCHIVE + ".sha256"]
        assert {p.name: p.read_bytes() for p in paths} == pair
        assert all(p.parent != directory for p in paths)
        notes = Path(command[command.index("--notes-file") + 1])
        assert notes.read_text(encoding="utf-8") == expected_notes
        assert hashlib.sha256(pair[_ARCHIVE]).hexdigest() in notes.read_text()
        uploaded.extend(paths)
        if upload_fails:
            raise subprocess.CalledProcessError(1, command)

    service.repository.sync_metadata.side_effect = change_originals
    release.run_checked.side_effect = intercept
    if upload_fails:
        with pytest.raises(subprocess.CalledProcessError):
            service.execute_release("1.2.3", tap=preview)
    else:
        service.execute_release("1.2.3", tap=preview)
    assert len(uploaded) == 2
    assert all(not path.parent.exists() for path in uploaded)


@pytest.mark.parametrize("reason", ["metadata", "head", "tree", "fork", "packaging"])
def test_release_stops_before_writes(
    service: release.ReleaseService, preview: Path, reason: str
) -> None:
    """A changed tree or inappropriate release must stop before any Git write."""
    plan = service.prepare_release.return_value
    if reason == "metadata":
        service._metadata_paths_changed.return_value = True
    elif reason == "tree":
        service._git_capture.return_value = "b" * 40
    elif reason == "fork":
        service.prepare_release.return_value = replace(plan, repo_slug="other/feelpp")
    elif reason == "packaging":
        service.prepare_release.return_value = replace(plan, release_kind="packaging")
    with pytest.raises((ValueError, RuntimeError)):
        service.execute_release("1.2.3", tap=preview)
    release.run_checked.assert_not_called()
