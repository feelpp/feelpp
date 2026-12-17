# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 Université de Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Exercise the source command without a Feel++ build or remote Git repositories."""

from __future__ import annotations

import errno
import hashlib
import os
import shutil
import subprocess
import tarfile
from pathlib import Path

import pytest
from feelpp.pkg.build import core_source
from feelpp.pkg.cli import main

REPO_ROOT = Path(__file__).resolve().parents[3]


def _git(repo: Path, *args: str) -> str:
    """Run Git in the fixture checkout and return its stripped standard output."""
    return subprocess.check_output(["git", "-C", str(repo), *args], text=True).strip()


@pytest.fixture
def checkout(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, str, str]:
    """Return a dirty checkout, its clean Git tree ID and the pinned napp tree ID.

    The miniature CMake project uses the real CPack exclusion rules. Edits to
    the profile and submodule after writing the trees expose accidental reads
    from the working directory.
    """
    if not shutil.which("git") or not shutil.which("cmake"):
        pytest.skip("Source export needs git and cmake")
    repo = tmp_path / "source tree"
    repo.mkdir()
    _git(repo, "init", "-q")
    module = repo / "feelpp/contrib/napp"
    module.mkdir(parents=True)
    _git(module, "init", "-q")
    (module / ".gitattributes").write_text(
        "CMakeLists.txt text\nLICENSE text eol=crlf\n"
    )
    (module / "CMakeLists.txt").write_text("# pinned\n")
    (module / "LICENSE").write_bytes(b"test notice\r\n")
    (module / "mesh.bin").write_bytes(b"\x00\r\n\xff")
    (module / "configure").write_text("#!/bin/sh\n")
    _git(
        module,
        "add",
        ".gitattributes",
        "CMakeLists.txt",
        "LICENSE",
        "mesh.bin",
        "configure",
    )
    _git(module, "update-index", "--chmod=+x", "configure")
    # git archive can read a tree directly. No author, remote or commit is needed.
    pin = _git(module, "write-tree")
    _git(
        repo,
        "update-index",
        "--add",
        "--cacheinfo",
        f"160000,{pin},feelpp/contrib/napp",
    )
    monkeypatch.setattr(core_source, "_CORE_MODULES", ("napp",))
    monkeypatch.setattr(
        core_source,
        "_CORE_PATHS",
        ("CMakeLists.txt", "feelpp/contrib", "packaging/homebrew"),
    )
    profile = repo / "packaging/homebrew/core.cmake"
    profile.parent.mkdir(parents=True)
    profile.write_text('set(CPACK_PACKAGE_CHECKSUM SHA256 CACHE STRING "")\n')
    rules = REPO_ROOT / "packaging/homebrew/source.cmake"
    shutil.copyfile(rules, profile.with_name("source.cmake"))
    (repo / "CMakeLists.txt").write_text(
        """cmake_minimum_required(VERSION 3.16)
project(feelpp VERSION 1.2.3 LANGUAGES NONE)
execute_process(COMMAND "${CMAKE_COMMAND}" -E touch probe.log)
file(MAKE_DIRECTORY "${CMAKE_SOURCE_DIR}/feelpp/feel/feelcore")
file(WRITE "${CMAKE_SOURCE_DIR}/._CMakeLists.txt" "macOS metadata")
file(WRITE "${CMAKE_BINARY_DIR}/feelpp/feel/feelcore/git.cpp" "// offline")
set(CPACK_SOURCE_GENERATOR TGZ)
set(CPACK_SOURCE_IGNORE_FILES "/build/" "/packaging/")
set(CPACK_SOURCE_PACKAGE_FILE_NAME "feelpp-1.2.3")
include(CPack)
add_custom_target(dist COMMAND "${CMAKE_CPACK_COMMAND}" --config CPackSourceConfig.cmake)
"""
    )
    (repo / ".gitattributes").write_text("CMakeLists.txt text\n")
    _git(repo, "add", ".gitattributes", "CMakeLists.txt", "packaging")
    tree = _git(repo, "write-tree")
    (module / "CMakeLists.txt").write_text("# dirty\n")
    (module / "secret.txt").write_text("untracked\n")
    profile.write_text('message(FATAL_ERROR "dirty profile")\n')
    return repo, tree, pin


def test_source_command_exports_pinned_inputs(
    checkout: tuple[Path, str, str], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Verify the pinned content, digest and permission bits through the CLI.

    An occupied destination must survive a retry unchanged. A second export
    under a restrictive umask and a temporary path containing ``build/`` must
    match the first archive byte for byte.
    """
    repo, tree, pin = checkout
    monkeypatch.chdir(repo)
    output = tmp_path / "artifacts"
    args = [
        "source",
        "--repo-root",
        str(repo),
        "--ref",
        tree,
        "--output-dir",
        str(output),
    ]
    assert main(args) == 0
    assert not (repo / "probe.log").exists()
    archive = output / "feelpp-1.2.3.tar.gz"
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    assert (output / (archive.name + ".sha256")).read_text().split() == [
        digest,
        archive.name,
    ]
    with tarfile.open(archive) as source:
        for member in source:
            assert not Path(member.name).name.startswith("._")
            assert member.mtime == member.uid == member.gid == 0
            assert not member.uname and not member.gname
        name = "feelpp-1.2.3/feelpp/contrib/napp"
        assert source.getmember(f"{name}/configure").mode == 0o755
        assert source.getmember(f"{name}/LICENSE").mode == 0o644
        assert not any("/packaging/" in path for path in source.getnames())
        assert source.extractfile(f"{name}/CMakeLists.txt").read() == b"# pinned\n"
        assert f"{name}/secret.txt" not in source.getnames()
        revisions = source.extractfile("feelpp-1.2.3/SOURCE_REVISIONS").read().decode()
        assert revisions.splitlines() == [f"{tree}  .", f"{pin}  feelpp/contrib/napp"]
    assert main(args) == 1
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == digest
    second = tmp_path / "second"
    # CPack sees the absolute source path, including this ignored parent.
    scratch = tmp_path / "build" / "tmp"
    scratch.mkdir(parents=True)
    monkeypatch.setattr(core_source.tempfile, "tempdir", str(scratch))
    old_mask = os.umask(0o077)
    try:
        assert main([*args[:-1], str(second)]) == 0
    finally:
        os.umask(old_mask)
    assert (second / archive.name).read_bytes() == archive.read_bytes()


@pytest.mark.parametrize(("autocrlf", "eol"), [("true", "lf"), ("false", "crlf")])
def test_source_ignores_local_git_line_endings(
    checkout: tuple[Path, str, str], tmp_path: Path, autocrlf: str, eol: str
) -> None:
    """Keep the same tarball across Git preferences, honoring explicit attributes."""
    repo, tree, _ = checkout
    module = "feelpp/contrib/napp"
    for path in (repo, repo / module):
        _git(path, "config", "core.autocrlf", "false")
        _git(path, "config", "core.eol", "lf")
    baseline = core_source.build_core_archive(repo, tmp_path / "baseline", ref=tree)

    for path in (repo, repo / module):
        _git(path, "config", "core.autocrlf", autocrlf)
        _git(path, "config", "core.eol", eol)
    archive = core_source.build_core_archive(repo, tmp_path / "candidate", ref=tree)

    with tarfile.open(archive) as source:
        root = "feelpp-1.2.3"
        expected = (repo / "CMakeLists.txt").read_bytes()
        assert source.extractfile(f"{root}/CMakeLists.txt").read() == expected
        prefix = f"{root}/{module}"
        assert source.extractfile(f"{prefix}/CMakeLists.txt").read() == b"# pinned\n"
        assert source.extractfile(f"{prefix}/LICENSE").read() == b"test notice\r\n"
        assert source.extractfile(f"{prefix}/mesh.bin").read() == b"\x00\r\n\xff"
    assert archive.read_bytes() == baseline.read_bytes()


def test_core_profile_keeps_meshes_under_prefix_after_reconfigure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Reconfigure without -C and install real mesh data only under the prefix."""
    if not shutil.which("cmake"):
        pytest.skip("Mesh installation needs CMake")
    home, workdir = tmp_path / "home", tmp_path / "workdir"
    home.mkdir()
    workdir.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("FEELPP_WORKDIR", str(workdir))
    monkeypatch.delenv("DESTDIR", raising=False)
    build, prefix = tmp_path / "build", tmp_path / "stage"
    profile = tmp_path / "feelpp-core.cmake"
    shutil.copyfile(REPO_ROOT / "packaging/homebrew/core.cmake", profile)
    (tmp_path / "CMakeLists.txt").write_text(
        "cmake_minimum_required(VERSION 3.22)\n"
        "project(Feel++ LANGUAGES NONE)\n"
        'add_subdirectory("${MESH_SOURCE}" data)\n'
    )
    configure = ["cmake", "-S", tmp_path, "-B", build]
    subprocess.run(
        [
            *configure,
            "-C",
            profile,
            f"-DMESH_SOURCE={REPO_ROOT / 'data'}",
            f"-DCMAKE_INSTALL_PREFIX={prefix}",
        ],
        check=True,
    )

    # Regeneration reuses the cache without the original command-line options.
    subprocess.run(configure, check=True)
    subprocess.run(["cmake", "--install", build], check=True)

    mesh = Path("geo/one-elt-meshes-2d/two_elements_mesh.msh")
    installed = prefix / "share/feelpp/data" / mesh
    assert installed.read_bytes() == (REPO_ROOT / "data" / mesh).read_bytes()
    assert not (home / "feel/geo").exists()
    assert not (workdir / "geo").exists()
    manifest = (build / "install_manifest.txt").read_text().splitlines()
    assert manifest and all(Path(name).is_relative_to(prefix) for name in manifest)


def test_source_command_can_retry_after_copy_failure(
    checkout: tuple[Path, str, str], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A partial checksum copy must leave the same output path free for a retry."""
    repo, tree, _ = checkout
    output = tmp_path / "artifacts"
    args = [
        "source",
        "--repo-root",
        str(repo),
        "--ref",
        tree,
        "--output-dir",
        str(output),
    ]
    copy = shutil.copyfile

    def fail_copy(src: Path, dst: Path) -> Path:
        """Simulate a full disk after writing part of the checksum file."""
        if src.name.endswith(".sha256"):
            dst.write_bytes(b"partial")
            raise OSError(errno.ENOSPC, "disk full")
        return copy(src, dst)

    with monkeypatch.context() as patch:
        patch.setattr(shutil, "copyfile", fail_copy)
        assert main(args) == 1
    assert not output.exists()
    assert main(args) == 0
    assert len(list(output.iterdir())) == 2


def test_missing_module_leaves_no_output(
    checkout: tuple[Path, str, str], tmp_path: Path
) -> None:
    """Report the missing submodule by path before creating the output directory."""
    repo, tree, _ = checkout
    (repo / "feelpp/contrib/napp").rename(tmp_path / "unavailable")
    output = tmp_path / "artifacts"
    with pytest.raises(ValueError, match="Missing local submodule feelpp/contrib/napp"):
        core_source.build_core_archive(repo, output, ref=tree)
    assert not output.exists()


@pytest.mark.parametrize(
    ("entry", "error"),
    [
        (".git/config", "Unexpected source archive entry"),
        ("feelpp/quickstart/main.cpp", "Unexpected source archive entry"),
        ("toolboxes/model.cpp", "Unexpected source archive entry"),
        ("CMakeLists.txt", "Missing core sources"),
    ],
)
def test_validate_archive(tmp_path: Path, entry: str, error: str) -> None:
    """Reject the bad digest first, then expose the layout error with a valid digest."""
    archive = tmp_path / "feelpp-1.tar.gz"
    checksum = tmp_path / "feelpp-1.tar.gz.sha256"
    with tarfile.open(archive, "w:gz") as source:
        source.addfile(tarfile.TarInfo(f"feelpp-1/{entry}"))
    checksum.write_text(f"wrong  {archive.name}\n")
    with pytest.raises(ValueError, match="Invalid checksum"):
        core_source.verify_core_archive(archive, checksum)
    checksum.write_text(
        f"{hashlib.sha256(archive.read_bytes()).hexdigest()}  {archive.name}\n"
    )
    with pytest.raises(ValueError, match=error):
        core_source.verify_core_archive(archive, checksum)
