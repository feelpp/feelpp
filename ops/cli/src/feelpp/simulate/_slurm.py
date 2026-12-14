# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
#
# SPDX-FileCopyrightText: 2026 University of Strasbourg
#
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Slurm launch plans for single-process Feel++ examples."""

from __future__ import annotations

import argparse
import os
import shlex
import shutil
from dataclasses import dataclass
from pathlib import Path

CLIENTS = ("srun", "sbatch")


def add_options(parser: argparse.ArgumentParser) -> None:
    """Add optional scheduling arguments to the run subcommand."""
    group = parser.add_argument_group("Slurm (one task, native or Apptainer)")
    group.add_argument(
        "--slurm",
        nargs="?",
        const="srun",
        choices=CLIENTS,
        help="run with srun or queue with sbatch",
    )
    group.add_argument("--partition", help="Slurm partition")
    group.add_argument("--account", help="Slurm account")
    group.add_argument("--time", help="Slurm time limit, e.g. 00:10:00")


def status() -> str:
    """Report local client availability separately from an active allocation."""
    clients = ", ".join(client for client in CLIENTS if shutil.which(client))
    allocation = "inside an allocation" if os.environ.get("SLURM_JOB_ID") else "no allocation"
    return f"{clients or 'no clients found'} ({allocation})"


@dataclass(frozen=True)
class Request:
    """An explicit request to run or submit a single task on shared storage."""

    client: str
    options: tuple[str, ...]

    @classmethod
    def from_args(cls, args: argparse.Namespace) -> Request | None:
        """Reject incompatible options before any download or output reservation."""
        options = tuple(
            f"--{name}={value}"
            for name in ("partition", "account", "time")
            if (value := getattr(args, name)) is not None
        )
        if not args.slurm:
            if options:
                raise ValueError("Use --slurm with --partition, --account or --time.")
            return None
        if args.runtime == "docker":
            raise ValueError("Slurm requires native Feel++ or Apptainer.")
        if not args.dry_run and not shutil.which(args.slurm):
            raise ValueError(f"{args.slurm} is unavailable. Check 'fpp info' or use --dry-run.")
        return cls(args.slurm, options)

    def wrap(self, launch: list[str], folder: Path) -> list[str]:
        """Start one Slurm job step, interactively or inside the batch allocation."""
        resources = ["--nodes=1", "--ntasks=1"]
        prefix = [self.client, *resources, f"--chdir={folder}", *self.options]
        if self.client == "sbatch":
            # Keep MPI under Slurm's process management in batch mode too.
            step = shlex.join(["srun", *resources, *launch])
            return [*prefix, "--wrap", "exec " + step]
        return [*prefix, *launch]
