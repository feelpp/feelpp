# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Smoke-test an installed feelpp-cli in a clean environment without a solver."""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
from importlib.metadata import distribution
from pathlib import Path


def main(version: str) -> None:
    """Check the console entry point, package metadata and both solver profiles."""
    package = distribution("feelpp-cli")
    if package.metadata.get("Requires-Python") != ">=3.11":
        raise SystemExit("The installed launcher must declare Python 3.11 or later")
    if package.version != version or package.requires:
        raise SystemExit(
            f"Unexpected feelpp-cli version or dependencies: {package.version}, {package.requires}"
        )

    command = Path(sys.executable).with_name("fpp")
    with tempfile.TemporaryDirectory() as work:

        def fpp(*args: str) -> str:
            return subprocess.check_output(
                [str(command), *args],
                cwd=work,
                env={"HOME": work, "PATH": str(command.parent)},
                text=True,
                timeout=20,
            )

        default = json.loads(fpp("catalog"))
        if default != json.loads(fpp("--release", "0.112.0", "catalog")):
            raise SystemExit("The default solver catalog changed")
        for release, model, case in (
            ("0.112.0", "solid", "cantilever"),
            ("0.112.1", "electric", "quarter-turn"),
        ):
            catalog = json.loads(fpp("--release", release, "catalog"))
            if catalog["release"] != f"v{release}":
                raise SystemExit(f"Wrong catalog for {release}")
            preview = fpp(
                "--release",
                release,
                "run",
                model,
                case,
                "--profile",
                "noble",
                "--runtime",
                "apptainer",
                "--dry-run",
            )
            expected = (f"feelpp_toolbox_{model}", f"feelpp-noble-v{release}.sif")
            if not all(token in preview for token in expected):
                raise SystemExit(f"Unexpected {release} preview: {preview}")
        if any(Path(work).iterdir()):
            raise SystemExit("Preview created files")


if __name__ == "__main__":
    main(sys.argv[1])
