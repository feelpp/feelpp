"""Prepare Debian component archives and share the CMake dist invocation."""

from __future__ import annotations

from pathlib import Path

from ..config import PackagingContext
from ..shell import run


def _component_preset(component: str) -> str:
    """Map a package such as ``feelpp-toolboxes`` to its CMake preset ``toolboxes``."""
    return component.removeprefix("feelpp-")


def _run_dist(
    build_args: list[str],
    *,
    cwd: Path,
    env: dict[str, str] | None = None,
    dry_run: bool = False,
) -> None:
    """Run the dist target in a build directory or with a named preset.

    Pass the directory or the ``--preset`` pair in ``build_args``. CMake runs
    in ``cwd`` with the supplied environment. A dry run only prints the command.
    """
    run(
        ["cmake", "--build", *build_args, "-t", "dist"],
        cwd=cwd,
        env=env,
        dry_run=dry_run,
    )


def _build_source_archive(
    context: PackagingContext,
    component: str,
    *,
    build_env: dict[str, str] | None = None,
    dry_run: bool = False,
) -> Path:
    """Configure a Debian component and return its last archive in lexical order.

    Both CMake commands use the same build environment. If the preset's build
    directory has no matching archive, a dry run returns a placeholder path
    and a real build raises ``FileNotFoundError``.
    """
    preset = _component_preset(component)
    configure_command = [
        "cmake",
        "--preset",
        preset,
        "-DFEELPP_ENABLE_GIT=OFF",
        "-DLIBBSON_DIR=/usr",
        "-DLIBMONGOC_DIR=/usr",
    ]
    if context.dist == "resolute":
        # Avoid Clang 21's recursive template canonicalization crash, and keep
        # archive preparation aligned with the compiler used by the DEB builds.
        configure_command.extend(
            [
                "-DCMAKE_C_COMPILER=/usr/bin/clang-20",
                "-DCMAKE_CXX_COMPILER=/usr/bin/clang++-20",
            ]
        )
        if component == "feelpp":
            configure_command.append("-DFEELPP_ENABLE_SIMPLE_WEB_SERVER=OFF")
    run(
        configure_command,
        cwd=context.repo_root,
        env=build_env,
        dry_run=dry_run,
    )
    _run_dist(
        ["--preset", preset],
        cwd=context.repo_root,
        env=build_env,
        dry_run=dry_run,
    )

    build_dir = context.repo_root / "build" / preset
    candidates = sorted(build_dir.glob(f"{component}-*.tar.gz"))
    if candidates:
        return candidates[-1]
    if dry_run:
        return build_dir / f"{component}-source.tar.gz"
    raise FileNotFoundError(f"Source archive not found for {component} in {build_dir}")
