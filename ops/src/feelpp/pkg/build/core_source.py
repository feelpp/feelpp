# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 Université de Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Assemble the portable Feel++ library sources from local Git objects."""

from __future__ import annotations

import gzip
import hashlib
import shutil
import tarfile
import tempfile
from pathlib import Path

from ..shell import run, run_capture
from .archive import _run_dist

# Each path is a gitlink in the parent tree. Its commit selects the dependency.
_CORE_MODULES = (
    "boost/hana",
    "bvh",
    "cpr",
    "indicators",
    "kwsys",
    "nanoflann",
    "napp",
    "range-v3",
    "spdlog",
    "tabulate",
)
_NAPP_WITHOUT_NOTICE = "8184b0896f758126b1cb8a76a2798e3575de42ff"
_EXCLUDED_COMPONENTS = {
    "quickstart",
    "examples",
    "mor",
    "toolboxes",
    "testsuite",
    "python",
}
_CORE_PATHS = (
    "CMakeLists.txt",
    "COPYING.adoc",
    "LICENSE",
    "README.adoc",
    "CTestConfig.cmake",
    "feelpp.version.cmake",
    "feelpp.package.cmake",
    "doc/stylesheet.css",
    "data",
    "feelpp/CMakeLists.txt",
    "feelpp/cmake/CMakeLists.txt",
    "feelpp/cmake/codes",
    "feelpp/cmake/machines",
    "feelpp/cmake/modules",
    "feelpp/cmake/templates",
    "feelpp/contrib/CMakeLists.txt",
    "feelpp/contrib/boost",
    "feelpp/contrib/ginac",
    "feelpp/contrib/gmsh",
    "feelpp/feel",
    "feelpp/tools",
    "packaging/homebrew/core.cmake",
    "packaging/homebrew/source.cmake",
    "packaging/homebrew/napp.LICENSE",
)


def _export(
    git: list[str], revision: str, dest: Path, paths: tuple[str, ...] = ()
) -> None:
    """Extract selected paths from a Git object into an existing or new directory.

    The command prefix selects the repository. An empty path list exports
    the whole revision. Git reads the object database, ignoring local edits.
    Use LF by default for both the main tree and the submodules. Explicit
    line endings and binary attributes in the selected tree still apply.
    """
    dest.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        snapshot = str(Path(tmp) / "snapshot.tar")
        run(
            [
                *git,
                "-c",
                "core.autocrlf=false",
                "-c",
                "core.eol=lf",
                "archive",
                "--format=tar",
                "--output",
                snapshot,
                revision,
                "--",
                *paths,
            ]
        )
        run(["cmake", "-E", "tar", "xf", snapshot], cwd=dest)


def _export_core(repo: Path, ref: str, src: Path) -> None:
    """Assemble the core tree, profile, dependency notices and revision list.

    Resolve ``ref`` once so all submodule pins come from the same tree. A linked
    worktree can use the main checkout's local submodule stores even when
    the submodule directories in the worktree are empty.
    """
    git = ["git", "-C", str(repo)]
    tree = run_capture(
        [*git, "rev-parse", "--verify", "--end-of-options", ref + "^{tree}"]
    ).strip()
    _export(git, tree, src, _CORE_PATHS)
    packaging = src / "packaging/homebrew"
    (packaging / "core.cmake").rename(src / "feelpp-core.cmake")
    common = Path(run_capture([*git, "rev-parse", "--git-common-dir"]).strip())
    revisions = [f"{tree}  ."]
    for name in _CORE_MODULES:
        path = f"feelpp/contrib/{name}"
        commit = run_capture([*git, "rev-parse", "--verify", f"{tree}:{path}"]).strip()
        module_git = ["git", "-C", str(repo / path)]
        if not (repo / path / ".git").exists():
            # A linked worktree may share the main checkout's submodule object store.
            # KWSys still uses the original submodule name "contrib/kwsys".
            module = path.removeprefix("feelpp/") if name == "kwsys" else path
            store = repo / common / "modules" / module
            if not store.is_dir():
                raise ValueError(f"Missing local submodule {path} at {commit}")
            module_git = ["git", "--git-dir", str(store)]
        _export(module_git, commit, src / path)
        # This revision predates the upstream MIT notice verified for these headers.
        if name == "napp" and commit == _NAPP_WITHOUT_NOTICE:
            (packaging / "napp.LICENSE").rename(src / path / "LICENSE")
        revisions.append(f"{commit}  {path}")

    (src / "SOURCE_REVISIONS").write_text("\n".join(revisions) + "\n", encoding="utf-8")


def _normalize_archive(archive: Path, checksum: Path) -> None:
    """Rewrite the tarball and its SHA-256 file in place.

    Drop AppleDouble entries, clear ownership and timestamps, and give
    directories and executables mode 0755 and other regular files mode 0644.
    """
    normalized = archive.with_suffix(".tmp")
    with (
        tarfile.open(archive, "r:gz") as source,
        normalized.open("wb") as stream,
        gzip.GzipFile(
            filename="", mode="wb", fileobj=stream, mtime=0, compresslevel=6
        ) as gz,
        tarfile.open(fileobj=gz, mode="w|") as target,
    ):
        for member in source:
            if Path(member.name).name.startswith("._"):
                continue
            member.uid = member.gid = member.mtime = 0
            member.uname = member.gname = ""
            if member.isdir() or member.isfile():
                member.mode = 0o755 if member.isdir() or member.mode & 0o111 else 0o644
            member.pax_headers.clear()
            payload = source.extractfile(member) if member.isfile() else None
            target.addfile(member, payload)

    normalized.replace(archive)
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    checksum.write_text(f"{digest}  {archive.name}\n", encoding="utf-8")


def verify_core_archive(
    archive: Path, checksum: Path, *, expected_tree: str | None = None
) -> str:
    """Check the digest and layout of a standalone Feel++ core archive.

    Parameters
    ----------
    archive, checksum
        Versioned source tarball and its SHA-256 sidecar.
    expected_tree
        When supplied, require this root Git tree in SOURCE_REVISIONS.

    Returns
    -------
    str
        SHA-256 of the verified archive.

    Raises
    ------
    ValueError
        The digest, filename, layout or requested Git tree does not match.
    """
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    if checksum.read_text(encoding="utf-8").split() != [digest, archive.name]:
        raise ValueError(f"Invalid checksum for {archive.name}")

    root = archive.name.removesuffix(".tar.gz")
    required = {
        "CMakeLists.txt",
        "feelpp-core.cmake",
        "SOURCE_REVISIONS",
        "feelpp/feel/feelcore/git.cpp",
        "feelpp/contrib/napp/LICENSE",
        *(f"feelpp/contrib/{name}/CMakeLists.txt" for name in _CORE_MODULES),
    }
    with tarfile.open(archive, "r:gz") as source:
        for member in source:
            path = Path(member.name).relative_to(root)
            parts = path.parts[1:] if path.parts[:1] == ("feelpp",) else path.parts
            if (
                ".git" in parts
                or ".." in parts
                or (parts and parts[0] in _EXCLUDED_COMPONENTS)
            ):
                raise ValueError(f"Unexpected source archive entry: {path}")
            if expected_tree is not None and str(path) == "SOURCE_REVISIONS":
                if not member.isfile() or "SOURCE_REVISIONS" not in required:
                    raise ValueError("Expected one regular SOURCE_REVISIONS file")
                with source.extractfile(member) as stream:
                    if stream.readline(128) != f"{expected_tree}  .\n".encode():
                        raise ValueError("Core archive belongs to a different Git tree")
            if member.isfile() and member.size:
                required.discard(str(path))
    if required:
        raise ValueError(f"Missing core sources: {', '.join(sorted(required))}")
    return digest


def _publish(archive: Path, checksum: Path, output: Path) -> Path:
    """Copy both artifacts to a sibling directory, then rename it into place.

    Raise ``FileExistsError`` if another builder acquired the output path during
    the build. A failed copy leaves the output path available for a retry.
    """
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        staged = Path(tmp)
        for artifact in (archive, checksum):
            shutil.copyfile(artifact, staged / artifact.name)
        # Reserve the name exclusively, even if a concurrent builder finished first.
        output.mkdir()
        try:
            staged.replace(output)
        except OSError:
            output.rmdir()
            raise
    return output / archive.name


def build_core_archive(repo: Path, output: Path, *, ref: str = "HEAD") -> Path:
    """Package the Feel++ core sources and their pinned dependencies.

    Git exports the selected tree into temporary storage. CMake configures
    the core profile and CPack builds the source distribution. This requires
    the core build dependencies on the packaging host.

    Parameters
    ----------
    repo : pathlib.Path
        Local Feel++ checkout with the pinned submodule objects available.
    output : pathlib.Path
        New directory for the tarball and its adjacent ``.sha256`` file.
        Missing parent directories are created.
    ref : str, optional
        Local tag, branch, commit or tree containing the Homebrew profile.
        Defaults to ``HEAD``. Staged and unstaged edits are ignored.

    Returns
    -------
    pathlib.Path
        Path to the verified and normalized ``.tar.gz`` file under ``output``.

    Raises
    ------
    FileExistsError
        The output path already exists or another writer creates it first.
    ValueError
        A submodule store is missing or the archive fails verification.
    subprocess.CalledProcessError
        Git cannot export the revision, or a CMake or CPack command fails.
    OSError
        A tool is unavailable or a file operation fails.

    Examples
    --------
    Save this as ``check_source.py`` and run it with the checkout path and
    revision, for example ``python check_source.py /path/to/feelpp HEAD``.
    Run it in a directory where ``dist-core`` does not yet exist.

    .. code-block:: python

        import sys
        from hashlib import sha256
        from pathlib import Path

        from feelpp.pkg.build.core_source import build_core_archive

        archive = build_core_archive(Path(sys.argv[1]), Path("dist-core"), ref=sys.argv[2])
        checksum = archive.with_name(archive.name + ".sha256")
        digest, name = checksum.read_text(encoding="utf-8").split()
        assert name == archive.name
        assert digest == sha256(archive.read_bytes()).hexdigest()
    """
    if output.exists():
        raise FileExistsError(f"Output directory already exists: {output}")
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "source"
        build = Path(tmp) / "build"
        _export_core(repo.resolve(), ref, src)
        run(
            [
                "cmake",
                "-S",
                str(src),
                "-B",
                str(build),
                "-C",
                str(src / "feelpp-core.cmake"),
                f"-DCPACK_PROJECT_CONFIG_FILE={src / 'packaging/homebrew/source.cmake'}",
            ],
            cwd=Path(tmp),
        )
        # Include the configured fallback even on machines where Git is unavailable.
        metadata = Path("feelpp/feel/feelcore/git.cpp")
        shutil.copyfile(build / metadata, src / metadata)
        _run_dist([str(build)], cwd=src)

        archives = list(build.glob("feelpp-*.tar.gz"))
        if len(archives) != 1:
            raise ValueError(f"Expected one core source archive, found {len(archives)}")
        archive = archives[0]
        checksum = archive.with_name(archive.name + ".sha256")
        verify_core_archive(archive, checksum)
        _normalize_archive(archive, checksum)

        return _publish(archive, checksum, output)
