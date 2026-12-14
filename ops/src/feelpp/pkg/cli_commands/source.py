# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 Université de Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Command line for preparing the standalone Feel++ source distribution."""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

from ..build.core_source import build_core_archive
from ..core.context import discover_repo_root


def _source(args: argparse.Namespace) -> int:
    """Build the archive, print its path after the build log and return zero.

    Discover the checkout when ``--repo-root`` is omitted. Translate tool and
    filesystem failures to ``RuntimeError`` for the shared CLI error handler.
    """
    try:
        archive = build_core_archive(
            args.repo_root or discover_repo_root(), args.output_dir, ref=args.ref
        )
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(f"Source packaging failed: {exc}") from exc
    except OSError as exc:
        raise RuntimeError(str(exc)) from exc

    print(archive)
    return 0


def register_source_command(
    subparsers: argparse._SubParsersAction[argparse.ArgumentParser],
) -> None:
    """Add ``fpp-pkg source`` to the host CLI without running the build.

    Parameters
    ----------
    subparsers : argparse._SubParsersAction
        Root command collection to update. The new command requires a fresh
        ``--output-dir`` and defaults to ``HEAD`` in the selected checkout.
    """
    parser = subparsers.add_parser(
        "source", help="Build a standalone Feel++ core source archive"
    )
    parser.add_argument("--repo-root", type=Path, help="Local Feel++ checkout")
    parser.add_argument(
        "--ref", default="HEAD", help="Local Git revision to export (default HEAD)"
    )
    parser.add_argument(
        "--output-dir", type=Path, required=True, help="New artifact directory"
    )
    parser.set_defaults(func=_source)
