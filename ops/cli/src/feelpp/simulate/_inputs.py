# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
#
# SPDX-FileCopyrightText: 2026 University of Strasbourg
#
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Verify the explicit input files of a manual study before reserving its output."""

from __future__ import annotations

import hashlib
import http.client
import io
import re
import sys
import urllib.request
import zipfile
from pathlib import Path
from typing import Any

from . import _external

# Reference ZIPs may contain fields, plots and measurements. Read only the
# small configuration and geometry files selected by the packaged catalog.
_MAX_FILE = 8 * 1024 * 1024
_MAX_ARCHIVE = 64 * 1024 * 1024


def _download(archive: dict[str, Any]) -> bytes:
    file_id = archive["file"]
    size = archive["bytes"]
    if not re.fullmatch("[0-9a-f]{24}", file_id) or not 0 < size <= _MAX_ARCHIVE:
        raise ValueError("Invalid input archive in the catalog.")
    url = f"https://girder.math.unistra.fr/api/v1/file/{file_id}/download"
    print(f"Reading study inputs from {url} ({size:,} bytes)", file=sys.stderr)
    try:
        with urllib.request.urlopen(url, timeout=60) as response:
            data = response.read(size + 1)
    except (OSError, http.client.HTTPException) as error:
        raise ValueError("Cannot download the study. Retry or use --inputs DIR.") from error
    if len(data) != size or hashlib.sha256(data).hexdigest() != archive["sha256"]:
        raise ValueError("Study archive size or SHA-256 mismatch.")
    return data


def _verified(name: str, data: bytes, digest: str) -> bytes:
    if len(data) > _MAX_FILE or hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"Study input SHA-256 mismatch for {name}.")
    return data


def read(archive: dict[str, Any], directory: Path | None) -> dict[str, bytes]:
    """Read the exact files needed by a release study, without extracting the ZIP.

    Parameters
    ----------
    archive
        Pinned Girder archive or Toolbox input location and per-file digests.
    directory
        Optional local folder containing the CFG and its sibling files.
        This replaces the archive download, including on a compute cluster.

    Returns
    -------
    dict
        Verified input bytes by plain file name, ready to write under the result folder.

    Raises
    ------
    ValueError
        A name, archive or input does not match the catalog.
    OSError
        A local file cannot be opened.
    """
    files = archive["files"]
    for name in files:
        if not re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9._-]*\.(cfg|json|geo|msh)", name):
            raise ValueError(f"Invalid study input name {name!r}.")

    inputs = {}
    source = archive.get("source")
    if directory is None and isinstance(source, Path):
        directory = source
    if directory is not None:
        for name, digest in files.items():
            path = directory.expanduser() / name
            if path.is_symlink() or not path.is_file():
                raise ValueError(f"Expected a regular study input at {path}.")
            with path.open("rb") as stream:
                inputs[name] = _verified(name, stream.read(_MAX_FILE + 1), digest)
        return inputs

    if source is not None:
        for name, digest in files.items():
            raw = _external.download(f"{source}/{name}", _MAX_FILE)
            inputs[name] = _verified(name, raw, digest)
        return inputs

    data = _download(archive)
    try:
        with zipfile.ZipFile(io.BytesIO(data)) as source:
            for name, digest in files.items():
                with source.open("inputs/" + name) as stream:
                    inputs[name] = _verified(name, stream.read(_MAX_FILE + 1), digest)
    except (KeyError, zipfile.BadZipFile) as error:
        raise ValueError("Invalid or incomplete study ZIP.") from error
    return inputs
