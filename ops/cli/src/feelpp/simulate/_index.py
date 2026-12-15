# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
#
# SPDX-FileCopyrightText: 2026 University of Strasbourg
#
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Store explicit selections outside the packaged launcher catalog."""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
from dataclasses import asdict
from pathlib import Path, PurePosixPath

from ._discovery import TOOLBOXES, Case


def _directory() -> Path:
    base = Path(os.environ.get("XDG_DATA_HOME", ""))
    if not base.is_absolute():
        base = Path.home() / ".local/share"
    return base / "feelpp/examples"


def _filename(case: Case) -> str:
    """Keep distinct checkouts separate and never use a CFG name as a disk path."""
    identity = [case.model, case.repo, case.origin, case.cfg]
    return hashlib.sha256(json.dumps(identity).encode()).hexdigest() + ".json"


def saved(model: str | None) -> list[Case]:
    """Read selected cases without consulting the network or the original checkout.

    Parameters
    ----------
    model
        Restrict the result to this toolbox, or use None for all toolboxes.

    Returns
    -------
    list of Case
        Saved snapshots ordered by toolbox, source, path and revision.

    Raises
    ------
    ValueError
        A record is invalid or does not match its file name.
    """
    records = []
    for path in _directory().glob("*.json"):
        try:
            case = Case(**json.loads(path.read_text(encoding="utf-8")))
            if (
                not all(isinstance(s, str) and s.isprintable() for s in asdict(case).values())
                or case.model not in TOOLBOXES
                or case.repo not in ("feelpp", "toolbox")
                or path.name != _filename(case)
            ):
                raise ValueError
        except (TypeError, ValueError) as error:
            raise ValueError(f"Invalid saved example in {path}.") from error
        if model is None or case.model == model:
            records.append(case)
    return sorted(records, key=lambda case: (case.model, case.key, case.origin))


def add(cases: list[Case], selector: str) -> Case:
    """Save one scan result atomically, replacing only the same source and path.

    Parameters
    ----------
    cases, selector
        Entries returned by a complete scan and a source-qualified key or unique CFG stem.

    Returns
    -------
    Case
        The snapshot written to the personal index.

    Raises
    ------
    ValueError
        No case or several cases match the selector.
    OSError
        The index directory or record could not be written.
    """
    matches = [case for case in cases if selector in (case.key, PurePosixPath(case.cfg).stem)]
    if len(matches) != 1:
        raise ValueError("Select exactly one CFG using a key from the scan.")
    case = matches[0]
    directory = _directory()
    directory.mkdir(mode=0o700, parents=True, exist_ok=True)
    target = directory / _filename(case)
    # A separate record per source avoids lost updates when adding different examples.
    temp = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=directory, delete=False
        ) as stream:
            temp = Path(stream.name)
            json.dump(asdict(case), stream, indent=2)
            stream.write("\n")
        temp.replace(target)
    finally:
        if temp is not None:
            temp.unlink(missing_ok=True)
    return case
