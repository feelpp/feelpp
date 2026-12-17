# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 Université de Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Prepare and check the standalone Feel++ core for a stable Homebrew release."""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

from feelpp.pkg.build.core_source import verify_core_archive
from feelpp.pkg.shell import run_capture, run_checked

from .models import SemanticVersion

_DOWNLOAD = "https://github.com/feelpp/feelpp/releases/download"
FORMULA_PATH = Path("Formula/feelpp.rb")
_SOURCE = re.compile(
    rf'^  url "{re.escape(_DOWNLOAD)}/v(?P<version>\d+\.\d+\.\d+)/'
    r'feelpp-(?P=version)\.tar\.gz"\n  sha256 "[0-9a-f]{64}"$',
    re.MULTILINE,
)


def _template(directory: Path) -> str:
    """Accept only the tap's single-archive layout, without old bottle checksums."""
    text = (directory / FORMULA_PATH).read_text(encoding="utf-8")
    fields = re.findall(r"^  (url|sha256|version|revision|resource|bottle)\b", text, re.MULTILINE)
    if fields != ["url", "sha256"] or not _SOURCE.search(text):
        raise ValueError("Expected a single release archive in Formula/feelpp.rb")
    return text


def _render(template: str, version: SemanticVersion, digest: str) -> str:
    """Change the stable source pair and preserve the tap's build and test logic."""
    url = f"{_DOWNLOAD}/v{version}/feelpp-{version}.tar.gz"
    return _SOURCE.sub(f'  url "{url}"\n  sha256 "{digest}"', template)


def _digest(archive: Path, checksum: Path, tree: str) -> str:
    """Apply the core exporter's checks to fresh, cached and release assets."""
    try:
        return verify_core_archive(archive, checksum, expected_tree=tree)
    except (tarfile.TarError, EOFError) as exc:
        raise ValueError(f"Cannot read core archive {archive.name}") from exc


def _bumped_tree(repo: Path, paths: tuple[Path, ...], work_tree: Path) -> str:
    """Overlay only version files on HEAD without changing the user's Git index."""
    with tempfile.TemporaryDirectory() as tmp:
        env = {"GIT_INDEX_FILE": str(Path(tmp) / "index"), "GIT_WORK_TREE": str(work_tree)}
        run_checked(["git", "read-tree", "HEAD"], cwd=repo, env_overrides=env)
        files = [str(path.relative_to(repo)) for path in paths]
        run_checked(["git", "add", "--", *files], cwd=repo, env_overrides=env)
        return run_capture(["git", "write-tree"], cwd=repo, env_overrides=env).strip()


def _assets(repo: Path, version: SemanticVersion, tree: str) -> Path:
    """Keep distinct source trees in separate directories under the ignored build root."""
    return repo / "build" / "releases" / f"v{version}" / tree


def _export(repo: Path, output: Path, tree: str) -> None:
    """Run the existing source exporter with its build output away from CLI JSON."""
    run_checked(
        [
            sys.executable,
            "-m",
            "feelpp.pkg",
            "source",
            "--repo-root",
            str(repo),
            "--ref",
            tree,
            "--output-dir",
            str(output),
        ],
        cwd=repo,
        stdout=2,
    )


def update_formula(
    repo: Path,
    tap: Path,
    version: SemanticVersion,
    paths: tuple[Path, ...],
    *,
    work_tree: Path,
    dry_run: bool,
) -> dict[str, str]:
    """Prepare the stable URL and digest in an isolated copy of the formula.

    Parameters
    ----------
    repo, tap
        Local Feel++ checkout and private copy of the tap.
    version, paths
        New stable version and the original paths of its version files.
    work_tree
        Private directory containing the updated version files.
    dry_run
        Build the archive in temporary storage.

    Returns
    -------
    dict
        Source tree, proposed archive location and SHA-256.
    """
    if version.prerelease or version.build:
        raise ValueError("Homebrew requires a stable X.Y.Z version")
    formula = tap / FORMULA_PATH
    template = _template(tap)
    try:
        tree = _bumped_tree(repo, paths, work_tree)
        destination = _assets(repo, version, tree)
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp) / "assets" if dry_run else destination
            if not directory.exists():
                _export(repo, directory, tree)
            archive = directory / f"feelpp-{version}.tar.gz"
            digest = _digest(archive, archive.with_name(archive.name + ".sha256"), tree)
    except subprocess.CalledProcessError as exc:
        raise RuntimeError("Cannot export the versioned Homebrew source tree") from exc

    rendered = _render(template, version, digest)
    if rendered != template:
        formula.write_text(rendered, encoding="utf-8")
    return {
        "tree": tree,
        "archive": str(destination / archive.name),
        "sha256": digest,
    }


def check_homebrew(
    repo: Path,
    tap: Path,
    version: SemanticVersion,
    tree: str,
    *,
    snapshot: Path | None = None,
) -> tuple[Path, Path, str]:
    """Validate the prepared archive against the final Git tree and tap.

    Parameters
    ----------
    repo, tap
        Local Feel++ and Homebrew tap checkouts.
    version, tree
        Stable version and Git tree to release.
    snapshot
        Private directory for the two copies to validate and upload. The
        caller owns the directory through publication. Omit for local checks.

    Returns
    -------
    tuple
        Verified archive and sidecar paths, followed by the archive SHA-256.
    """
    if version.prerelease or version.build:
        raise ValueError("Homebrew requires a stable X.Y.Z version")
    archive = _assets(repo, version, tree) / f"feelpp-{version}.tar.gz"
    if not archive.is_file():
        raise ValueError(f"Run fpp-version bump {version} with the tap for this Git tree")
    checksum = archive.with_name(archive.name + ".sha256")
    if snapshot is not None:
        archive = shutil.copyfile(archive, snapshot / archive.name)
        checksum = shutil.copyfile(checksum, snapshot / checksum.name)
    digest = _digest(archive, checksum, tree)
    template = _template(tap)
    if _render(template, version, digest) != template:
        raise ValueError("Homebrew formula and release archive disagree")
    return archive, checksum, digest
