"""Register the packaging backends, compatibility aliases and host commands."""

from __future__ import annotations

import argparse

from ..backends.debian.commands import (
    register_backend_commands as register_debian_backend_commands,
)
from ..backends.debian.commands import register_commands as register_debian_commands
from ..backends.spack.commands import register_commands as register_spack_commands
from .image import register_image_commands as register_top_level_image_commands
from .source import register_source_command

BACKEND_COMMAND_REGISTRARS = (
    register_spack_commands,
    register_debian_backend_commands,
)


def register_all_commands(
    subparsers: argparse._SubParsersAction[argparse.ArgumentParser],
) -> None:
    """Populate the top-level ``fpp-pkg`` parser in place.

    Parameters
    ----------
    subparsers : argparse._SubParsersAction
        Command collection from the root parser. Register it once to avoid
        duplicate names for the Debian aliases, image and source commands.
    """
    for registrar in BACKEND_COMMAND_REGISTRARS:
        registrar(subparsers)
    # Top-level Debian commands remain available as compatibility aliases.
    register_debian_commands(subparsers, include_image=False)
    register_top_level_image_commands(subparsers)
    register_source_command(subparsers)
