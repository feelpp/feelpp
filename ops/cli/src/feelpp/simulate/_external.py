# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Read the Toolbox manual's release-specific catalog without importing code."""

from __future__ import annotations

import http.client
import json
import re
import urllib.request
from pathlib import Path
from typing import Any

API = "https://feelpp.github.io/toolbox/toolboxes/latest/_attachments/fpp"
_MAX_CATALOG = 2 * 1024 * 1024
_CASE = re.compile(r"[a-z0-9][a-z0-9._-]{0,127}")
_FILE = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]{0,127}\.(?:cfg|geo|json|msh)")
_DIRECTORY = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*(?:/[A-Za-z0-9_][A-Za-z0-9_.-]*)*")
Record = dict[str, Any]


def _unique(pairs: list[tuple[str, Any]]) -> Record:
    result: Record = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate Toolbox catalog key {key!r}.")
        result[key] = value
    return result


def download(url: str, limit: int) -> bytes:
    """Read bounded data from the published manual, including on a login node."""
    try:
        with urllib.request.urlopen(url, timeout=15) as response:
            if response.geturl() != url:
                raise ValueError("Unexpected redirect from the Toolbox manual.")
            raw = response.read(limit + 1)
    except (OSError, http.client.HTTPException) as exc:
        raise ValueError(
            f"Cannot read {url}. Use --catalog FILE with a local Toolbox catalog."
        ) from exc
    if len(raw) > limit:
        raise ValueError("Toolbox download exceeds its size limit.")
    return raw


def _validate(key: str, spec: Any, release: Record) -> None:
    if key in release["examples"]:
        raise ValueError(f"The Toolbox catalog cannot replace packaged example {key!r}.")
    model, _, case = key.partition(" ")
    if not _CASE.fullmatch(model) or not _CASE.fullmatch(case):
        raise ValueError(f"Invalid Toolbox selector {key!r}.")
    if not isinstance(spec, dict) or set(spec) != {"config", "directory", "profiles", "files"}:
        raise ValueError(f"Invalid Toolbox recipe for {key!r}.")
    cfg, folder, profiles, files = (spec[k] for k in ("config", "directory", "profiles", "files"))
    if (
        not isinstance(folder, str)
        or not _DIRECTORY.fullmatch(folder)
        or not isinstance(profiles, list)
        or not profiles
        or not all(isinstance(p, str) and p in release["profiles"] for p in profiles)
        or not isinstance(files, dict)
        or not 1 <= len(files) <= 32
        or not isinstance(cfg, str)
        or not cfg.endswith(".cfg")
        or cfg not in files
    ):
        raise ValueError(f"Invalid Toolbox settings for {key!r}.")
    for name, digest in files.items():
        if (
            not _FILE.fullmatch(name)
            or not isinstance(digest, str)
            or not re.fullmatch("[0-9a-f]{64}", digest)
        ):
            raise ValueError(f"Invalid input or SHA-256 for {key!r}.")


def load(release: Record, path: Path | None) -> dict[str, Record]:
    """Resolve reviewed study data against drivers in the installed launcher.

    Read only metadata. A local manifest uses sibling model/case folders
    and never consults the website. Driver paths, options, packages and
    image selection always come from the packaged release.
    """
    base = f"{API}/{release['release']}"
    if path is None:
        raw = download(f"{base}/catalog.json", _MAX_CATALOG)
    else:
        path = path.expanduser().resolve(strict=True)
        with path.open("rb") as stream:
            raw = stream.read(_MAX_CATALOG + 1)
        if len(raw) > _MAX_CATALOG:
            raise ValueError("Toolbox catalog exceeds its size limit.")
    try:
        data = json.loads(raw, object_pairs_hook=_unique)
    except (json.JSONDecodeError, UnicodeError, RecursionError) as exc:
        raise ValueError("Invalid Toolbox catalog JSON.") from exc
    if (
        not isinstance(data, dict)
        or set(data) != {"schema", "release", "examples"}
        or data["schema"] != "feelpp-toolbox/v1"
        or data["release"] != release["release"]
        or not isinstance(data["examples"], dict)
    ):
        raise ValueError(f"Expected a Toolbox v1 catalog for {release['release']}.")
    drivers = {key.split()[0]: item for key, item in release["examples"].items()}
    studies = {}
    for key, spec in data["examples"].items():
        _validate(key, spec, release)
        model, case = key.split()
        if model not in drivers:
            continue  # An older launcher can still use the models it knows.
        driver = drivers[model]
        if not set(spec["profiles"]).issubset(driver["profiles"]):
            raise ValueError(f"Unsupported driver profile for {key!r}.")
        if path is None:
            source: Path | str = f"{base}/{model}/{case}"
        else:
            source = path.parent / model / case
            if source.resolve() != source:
                raise ValueError(f"Unexpected symlink in the input path for {key!r}.")
        studies[key] = {
            "program": driver["program"],
            "packages": driver["packages"],
            "profiles": spec["profiles"],
            "config": spec["config"],
            "directory": spec["directory"],
            "input_archive": {"source": source, "files": spec["files"]},
        }
    return studies


def resolve(release: Record, model: str, case: str, path: Path | None) -> Record:
    """Prefer a packaged command, then look up only well-formed study selectors."""
    key = f"{model} {case}"
    if key in release["examples"]:
        return release["examples"][key]
    if _CASE.fullmatch(case) and any(k.split()[0] == model for k in release["examples"]):
        studies = load(release, path)
        if key in studies:
            return studies[key]
    raise ValueError("Unknown example. Run 'fpp list --online' to see available cases.")
