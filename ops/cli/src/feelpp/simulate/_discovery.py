# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
#
# SPDX-FileCopyrightText: 2026 University of Strasbourg
#
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Find example inputs without loading a model or starting a solver."""

from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

# Keep the manual snapshot independent of the solver release.
_MANUAL_COMMIT = "d63ee06fe24ce720903b77b01998411afc43d284"
_INPUTS = (".cfg", ".json", ".geo", ".msh")
TOOLBOXES = (
    "advection",
    "alemesh",
    "cfpdes",
    "electric",
    "fluid",
    "fsi",
    "generator",
    "hdg",
    "heat",
    "heatfluid",
    "levelset",
    "maxwell",
    "multifluid",
    "solid",
    "thermoelectric",
)


def _prefix(model: str, repo: str) -> str:
    """Map the launcher name to the current source layout in each repository."""
    if repo == "feelpp":
        folder = "coefficientformpdes" if model == "cfpdes" else model
        return f"toolboxes/{folder}/"
    module = {"solid": "csm", "fluid": "cfd"}.get(model, model)
    return f"toolboxes/modules/{module}/examples/"


@dataclass(frozen=True)
class Case:
    """Describe a CFG and its immediate input files at discovery time."""

    model: str
    repo: str
    origin: str
    cfg: str
    fingerprint: str

    @property
    def key(self) -> str:
        """Return the source-qualified identifier accepted by --add."""
        return self.repo + ":" + self.cfg.removeprefix(_prefix(self.model, self.repo))


def _blob(path: Path) -> str:
    """Compute a Git blob ID for comparison with tree metadata, in bounded memory."""
    with path.open("rb") as stream:
        size = os.fstat(stream.fileno()).st_size
        digest = hashlib.sha1(f"blob {size}\0".encode(), usedforsecurity=False)
        while chunk := stream.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def _raise(error: OSError) -> None:
    raise error


def _local(root: Path, prefix: str) -> Iterator[tuple[str, str]]:
    """Include uncommitted inputs and skip symlinks, including linked directories."""
    folder = root / prefix
    if not folder.is_dir():
        return
    if folder.resolve() != folder:
        raise ValueError(f"Refusing a symlink in {prefix}")
    for directory, _, filenames in os.walk(folder, onerror=_raise):
        for name in filenames:
            path = Path(directory) / name
            if name.endswith(_INPUTS) and not path.is_symlink() and path.is_file():
                yield path.relative_to(root).as_posix(), _blob(path)


def _online(repo: str, commit: str, prefix: str) -> Iterator[tuple[str, str]]:
    """Read only regular files in a complete tree at the pinned revision."""
    endpoint = f"repos/feelpp/{repo}/git/trees/{commit}?recursive=1"
    try:
        raw = subprocess.check_output(
            ["gh", "api", "--hostname", "github.com", endpoint],
            stderr=subprocess.DEVNULL,
            timeout=30,
        )
    except FileNotFoundError as error:
        raise ValueError(
            "Install GitHub CLI (gh) for --online or scan a local checkout."
        ) from error
    except (OSError, subprocess.SubprocessError) as error:
        raise ValueError(f"Cannot read feelpp/{repo}. Check 'gh auth status' and retry.") from error

    tree = json.loads(raw)
    if (
        not isinstance(tree, dict)
        or tree.get("truncated") is not False
        or not isinstance(tree.get("tree"), list)
    ):
        raise ValueError(f"Incomplete GitHub tree for feelpp/{repo}. Try a local checkout.")
    for item in tree["tree"]:
        path = item.get("path") if isinstance(item, dict) else None
        if not isinstance(path, str) or not path:
            raise ValueError(f"Invalid GitHub tree for feelpp/{repo}.")
        if not path.startswith(prefix) or not path.endswith(_INPUTS):
            continue
        if item.get("mode") in ("100644", "100755"):
            if not re.fullmatch("[0-9a-f]{40}", str(item.get("sha"))):
                raise ValueError(f"Invalid GitHub file ID for feelpp/{repo}.")
            yield path, item["sha"]


def _cases(model: str, repo: str, origin: str, items: Iterator[tuple[str, str]]) -> Iterator[Case]:
    """Group siblings so an edited model can invalidate an unchanged CFG snapshot."""
    if not origin.isprintable():
        raise ValueError("Invalid checkout path.")
    folders: dict[str, dict[str, str]] = {}
    for path, oid in items:
        if not path.isprintable() or ".." in PurePosixPath(path).parts:
            raise ValueError("Invalid input path in the scan.")
        parent, name = path.rsplit("/", 1)
        folders.setdefault(parent, {})[name] = oid
    for parent, files in sorted(folders.items()):
        fingerprint = hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest()
        for name in sorted(files):
            if name.endswith(".cfg"):
                yield Case(model, repo, origin, f"{parent}/{name}", fingerprint)


def _nearby() -> tuple[str, Path]:
    """Look for the enclosing checkout, then the installed Feel++ data directory."""
    cwd = Path.cwd()
    for root in (cwd, *cwd.parents):
        if (root / "toolboxes/modules").is_dir():
            return "toolbox", root
        if (root / "toolboxes").is_dir():
            return "feelpp", root
    data = Path(os.environ.get("FEELPP_DATADIR", "/usr/share/feelpp/data")) / "testcases"
    if (data / "toolboxes").is_dir():
        return "feelpp", data
    raise ValueError(
        "Run inside a checkout, supply --feelpp DIR or --toolbox DIR, or use --online."
    )


def scan(
    model: str,
    *,
    feelpp: Path | None,
    toolbox: Path | None,
    online: bool,
    commit: str,
) -> list[Case]:
    """Discover CFG files in the current layouts of the selected repositories.

    Parameters
    ----------
    model
        Toolbox name used by the launcher.
    feelpp, toolbox
        Local checkout roots. With neither, look nearby or under FEELPP_DATADIR.
    online, commit
        Read both pinned GitHub trees instead, using the catalog commit for Feel++.

    Returns
    -------
    list of Case
        One entry per CFG, independent of the number of possible run variants.

    Raises
    ------
    ValueError
        A source is invalid, an online listing is incomplete or no CFG was found.
    OSError
        A local input is inaccessible.
    """
    if model not in TOOLBOXES:
        raise ValueError("Unknown toolbox.")
    roots = {"feelpp": feelpp, "toolbox": toolbox}
    cases = []
    if online:
        if feelpp or toolbox:
            raise ValueError("Use --online separately from local paths.")
        for repo, revision in (("feelpp", commit), ("toolbox", _MANUAL_COMMIT)):
            if not re.fullmatch("[0-9a-f]{40}", revision):
                raise ValueError("Online discovery requires a pinned commit.")
            files = _online(repo, revision, _prefix(model, repo))
            cases.extend(_cases(model, repo, revision, files))
    else:
        if not (feelpp or toolbox):
            repo, root = _nearby()
            roots[repo] = root
        for repo, location in roots.items():
            if location is None:
                continue
            root = location.expanduser().resolve(strict=True)
            if root.name == "toolboxes" and not (root / "toolboxes").is_dir():
                root = root.parent
            manual = (root / "toolboxes/modules").is_dir()
            if not (root / "toolboxes").is_dir() or manual != (repo == "toolbox"):
                raise ValueError(f"Expected a feelpp/{repo} checkout for --{repo} at {root}.")
            files = _local(root, _prefix(model, repo))
            cases.extend(_cases(model, repo, str(root), files))
    if not cases:
        raise ValueError(f"No {model} CFG files found in the selected sources.")
    return cases
