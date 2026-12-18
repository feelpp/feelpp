# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Exercise the release CLI with a local catalog and deterministic registry responses."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path
from unittest.mock import Mock

import pytest
from feelpp.ops.version import cli, release
from feelpp.ops.version.models import ReleasePlan, SemanticVersion

from ops.tests.version.support import VersionRepoMixin


@pytest.fixture
def checkout(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Prepare a stable source tree and replace network access and publication commands."""
    root = VersionRepoMixin().make_repo(str(tmp_path))
    service = release.ReleaseService(root)
    service.repository.bump_upstream(SemanticVersion.parse("1.2.3"))
    monkeypatch.delenv("FEELPP_HOMEBREW_TAP", raising=False)
    monkeypatch.setattr(cli, "ReleaseService", Mock(return_value=service))
    monkeypatch.setattr(service, "_current_branch", Mock(return_value="develop"))
    monkeypatch.setattr(service, "_repo_slug", Mock(return_value="feelpp/feelpp"))
    monkeypatch.setattr(service, "_git_capture", Mock(return_value="a" * 40))
    for method in (
        "_ensure_clean_worktree",
        "_ensure_head_pushed",
        "_ensure_tag_absent",
        "_ensure_github_checks_green",
    ):
        monkeypatch.setattr(service, method, Mock())
    monkeypatch.setattr(service, "_generated_notes_preview", Mock(return_value="## Changes"))
    monkeypatch.setattr(service, "_publication_notes", Mock(return_value=""))
    monkeypatch.setattr(
        release, "run_checked", Mock(side_effect=AssertionError("unexpected write"))
    )
    monkeypatch.setattr(release.subprocess, "run", Mock(return_value=Mock(returncode=0)))

    def index(url: str) -> str:
        """Only Noble has development files at the release version."""
        version = "1.2.3-1" if "/noble/" in url else "1.2.2-1"
        return (
            f"Package: libfeelpp-dev\nVersion: {version}\n\n"
            "Package: python3-feelpp\nVersion: 1.2.3-1\n\n"
            "Package: python3-feelpp-toolboxes\nVersion: 1.2.3-1\n\n"
            "Package: python3-feelpp-mor\nVersion: 1.2.3-1\n"
        )

    monkeypatch.setattr(service, "_fetch_package_index", index)
    presets = [{"name": "release-clang-spack-macosx"}, {"name": "release-clang-spack-cpu-openmpi5"}]
    (root / "CMakePresets.json").write_text(
        json.dumps({"configurePresets": presets, "buildPresets": presets}), encoding="utf-8"
    )
    for env in ("openmpi-macosx", "openmpi5"):
        folder = root / "packaging/spack/environments/cpu" / env
        folder.mkdir(parents=True)
        (folder / "spack.yaml").write_text("spack: {}\n", encoding="utf-8")
    return root


def test_release_plan_accepts_existing_markdown_callers() -> None:
    """Keep the original keyword, positional slot and dataclass replacement behavior."""
    notes = "## Packages\n\nInstall the core."
    changes = "## Changes"
    plan = ReleasePlan(
        requested_version="1.2.3",
        release_kind="upstream",
        tag="v1.2.3",
        title="v1.2.3",
        previous_tag=None,
        repo_slug="feelpp/feelpp",
        branch="develop",
        channel="latest",
        head_sha="a" * 40,
        prerelease=False,
        package_notes=notes,
        generated_notes_preview=changes,
        package_checks=(),
        container_checks=(),
        dry_run=True,
    )
    positional = ReleasePlan(
        "1.2.3",
        "upstream",
        "v1.2.3",
        "v1.2.3",
        None,
        "feelpp/feelpp",
        "develop",
        "latest",
        "a" * 40,
        False,
        notes,
        changes,
        (),
        (),
        True,
    )

    assert positional == plan
    assert plan.as_dict()["package_notes"] == notes
    assert positional.release_notes == f"{notes}\n\n{changes}"
    assert replace(plan, package_notes="New guide").release_notes == f"New guide\n\n{changes}"


def test_native_recipes_do_not_require_a_rolling_image(
    checkout: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Verify platform selection and parity of the readable preview and JSON body."""
    args = ["release", "1.2.3", "--previous-tag", "v1.2.2", "--dry-run"]
    assert cli.main(args) == 0
    plan = json.loads(capsys.readouterr().out)
    notes = plan["release_notes"]
    assert [line for line in notes.splitlines() if line.startswith("## ")] == [
        "## Packaging",
        "## Recipes",
        "## Containers",
        "## Changes",
    ]
    assert "### Homebrew" not in notes
    assert "[Recipes](#recipes) · Spack | macOS and Linux" in notes
    assert "/blob/v1.2.3/packaging/spack/environments/cpu/openmpi5/spack.yaml" in notes
    assert "fpp-spack activate openmpi-macosx" in notes
    assert "cmake --build --preset release-clang-spack-cpu-openmpi5" in notes
    assert "-full" not in notes
    assert "libfeelpp-dev=1.2.3-1" in notes.split("### resolute")[0]
    assert "libfeelpp-dev" not in notes.split("### resolute")[1]
    assert cli.main([*args, "--pretty"]) == 0
    assert capsys.readouterr().out.endswith(f"\n\n{notes}\n")


@pytest.mark.parametrize("missing", ["configurePresets", "buildPresets", "manifest"])
def test_missing_spack_inputs_hide_only_the_affected_platform(
    checkout: Path, capsys: pytest.CaptureFixture[str], missing: str
) -> None:
    """A missing macOS input must leave the Linux recipe and its release link intact."""
    if missing == "manifest":
        (checkout / "packaging/spack/environments/cpu/openmpi-macosx/spack.yaml").unlink()
    else:
        presets = checkout / "CMakePresets.json"
        catalog = json.loads(presets.read_text(encoding="utf-8"))
        catalog[missing].pop(0)
        presets.write_text(json.dumps(catalog), encoding="utf-8")
    assert cli.main(["release", "1.2.3", "--previous-tag", "v1.2.2", "--dry-run"]) == 0
    notes = json.loads(capsys.readouterr().out)["release_notes"]
    assert "macOS" not in notes
    assert "openmpi-macosx" not in notes
    assert "[Recipes](#recipes) · Spack | Linux" in notes
    assert "fpp-spack activate openmpi5" in notes


@pytest.mark.parametrize(
    "catalog",
    [
        b'{"configurePresets":null}',
        b'{"buildPresets":7}',
        b'{"configurePresets":[{"name":[]}]}',
        b'{"buildPresets":[{"name":{}}]}',
        b"\xff",
    ],
)
def test_invalid_preset_catalog_keeps_packages_and_images(
    checkout: Path, capsys: pytest.CaptureFixture[str], catalog: bytes
) -> None:
    """An unusable preset catalog must only remove native Spack instructions."""
    (checkout / "CMakePresets.json").write_bytes(catalog)
    assert cli.main(["release", "1.2.3", "--previous-tag", "v1.2.2", "--dry-run"]) == 0
    notes = json.loads(capsys.readouterr().out)["release_notes"]

    assert "Recipes" not in notes
    assert "Spack" not in notes
    assert "## Packaging" in notes
    assert "## Containers" in notes
    assert "## Changes" in notes


def test_malformed_preset_rows_leave_valid_recipes_available(
    checkout: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Ignore non-string names without losing valid entries in the same list."""
    path = checkout / "CMakePresets.json"
    catalog = json.loads(path.read_text(encoding="utf-8"))
    catalog["buildPresets"].extend([None, {}, {"name": []}])
    path.write_text(json.dumps(catalog), encoding="utf-8")

    assert cli.main(["release", "1.2.3", "--previous-tag", "v1.2.2", "--dry-run"]) == 0
    notes = json.loads(capsys.readouterr().out)["release_notes"]
    assert "fpp-spack activate openmpi-macosx" in notes
    assert "fpp-spack activate openmpi5" in notes


def test_packaging_update_omits_source_recipes(
    checkout: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """A packaging tag only lists packages and images for its selected suite."""
    args = ["release", "1.2.3-1", "--dist", "noble", "--previous-tag", "v1.2.3", "--dry-run"]
    assert cli.main(args) == 0
    plan = json.loads(capsys.readouterr().out)
    assert plan["release_kind"] == "packaging"
    assert plan["tag"].startswith("pkg/")
    assert "Recipes" not in plan["release_notes"]
    assert "[Packaging](#packaging) · Ubuntu |" in plan["release_notes"]
    assert "Spack" not in plan["release_notes"]
    assert "libfeelpp-dev=1.2.3-1" in plan["release_notes"]


def test_numeric_upstream_prerelease_keeps_source_recipes(
    checkout: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    """The same spelling as a Debian revision can be the upstream version itself."""
    service = cli.ReleaseService(checkout)
    service.repository.bump_upstream(SemanticVersion.parse("1.2.3-1"))
    index = "Package: python3-feelpp\nVersion: 1.2.3~1-1\n"
    monkeypatch.setattr(service, "_fetch_package_index", Mock(return_value=index))
    args = ["release", "1.2.3-1", "--dist", "resolute", "--previous-tag", "v1.2.2", "--dry-run"]
    assert cli.main(args) == 0
    plan = json.loads(capsys.readouterr().out)
    assert plan["tag"] == "v1.2.3-1"
    assert plan["prerelease"]
    assert "### Spack" in plan["release_notes"]


@pytest.mark.parametrize(
    ("upstream", "package", "tag"),
    [("1.2.3", "1.2.3-1", "pkg/1.2.3-1"), ("1.2.3-1", "1.2.3~1-1", "v1.2.3-1")],
)
def test_publication_preserves_upstream_citation_versions(
    checkout: Path,
    monkeypatch: pytest.MonkeyPatch,
    upstream: str,
    package: str,
    tag: str,
) -> None:
    """Exercise real citation writes for both meanings of 1.2.3-1 and mock Git and GitHub."""
    service = cli.ReleaseService(checkout)
    if upstream != "1.2.3":
        service.repository.bump_upstream(SemanticVersion.parse(upstream))
    index = f"Package: python3-feelpp\nVersion: {package}\n"
    monkeypatch.setattr(service, "_fetch_package_index", Mock(return_value=index))
    files = [checkout / name for name in ("CITATION.cff", "codemeta.json", ".zenodo.json")]
    original = [path.read_bytes() for path in files]
    monkeypatch.setattr(
        service, "_metadata_paths_changed", lambda: [p.read_bytes() for p in files] != original
    )
    commands = Mock()
    monkeypatch.setattr(release, "run_checked", commands)

    plan = service.execute_release("1.2.3-1", dists=("resolute",), previous_tag="v1.2.2")

    assert plan.tag == tag
    assert [path.read_bytes() for path in files] == original
    assert [call.args[0][:2] for call in commands.call_args_list] == [
        ["git", "tag"],
        ["git", "push"],
        ["gh", "release"],
    ]
    assert commands.call_args_list[1].args[0][-1] == f"refs/tags/{tag}"


def test_unrelated_package_cannot_supply_a_missing_version(
    checkout: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    """Reject an APT index that only contains the requested version in another stanza."""
    service = cli.ReleaseService(checkout)
    index = "Package: python3-feelpp\nVersion: 1.2.2-1\n\nPackage: other\nVersion: 1.2.3-1\n"
    monkeypatch.setattr(service, "_fetch_package_index", Mock(return_value=index))
    assert cli.main(["release", "1.2.3", "--dist", "resolute", "--dry-run"]) == 1
    output = capsys.readouterr()
    assert "python3-feelpp version 1.2.3-1 was not found" in output.err
    assert not output.out
