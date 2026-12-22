# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
#
# SPDX-FileCopyrightText: 2026 University of Strasbourg
#
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Launch a cataloged Feel++ example with native tools, Docker or Apptainer."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shlex
import shutil
import subprocess
import sys
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path
from typing import Any

from . import _discovery, _external, _index, _inputs, _slurm

Record = dict[str, Any]
DEFAULT_RELEASE = "0.112.0"
RELEASES = {DEFAULT_RELEASE: "release.json", "0.112.1": "release-0.112.1.json"}


def catalog(release: str = DEFAULT_RELEASE) -> Record:
    """Load an independent copy of the bundled release catalog.

    Parameters
    ----------
    release
        A bundled solver version with an optional leading v.

    Returns
    -------
    dict
        Release metadata, registry, profiles keyed by distribution and examples
        keyed by toolbox and case. Each example includes its CFG directory.

    """
    version = release.removeprefix("v")
    if version not in RELEASES:
        raise ValueError(f"Unknown Feel++ release {release!r}. Choose from {', '.join(RELEASES)}.")
    manifest = files("feelpp.simulate").joinpath(RELEASES[version])
    data = json.loads(manifest.read_text(encoding="utf-8"))
    if data["release"] != f"v{version}":
        raise ValueError(f"Expected bundled metadata for Feel++ {version}.")
    return data


def _probe(argv: list[str]) -> str:
    try:
        return subprocess.check_output(
            argv, text=True, stderr=subprocess.DEVNULL, timeout=5
        ).strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def _host_profile() -> str | None:
    if platform.machine() not in ("x86_64", "amd64"):
        return None
    try:
        system = platform.freedesktop_os_release()
    except OSError:
        return None
    if system.get("ID") not in ("ubuntu", "debian"):
        return None
    return system.get("VERSION_CODENAME")


def _native_ready(profile: Record, example: Record) -> bool:
    if not os.access(Path("/usr/bin") / example["program"], os.X_OK):
        return False
    if "input_archive" not in example and not Path(example["config"]).is_file():
        return False
    installed = _probe(
        ["dpkg-query", "-W", r"-f=${db:Status-Status} ${Version}\n", *example["packages"]]
    )
    return installed.splitlines() == ["installed " + profile["package"]] * len(example["packages"])


def _module_paths(example: Record) -> tuple[Path, Path] | None:
    """Find a non-system installation exposed by a module in the current shell."""
    binary = shutil.which(example["program"])
    if not binary:
        return None
    executable = Path(binary).resolve()
    if not executable.is_file() or executable.parent == Path("/usr/bin"):
        return None  # The distribution packages must pass the version check.
    if "input_archive" in example:
        # The study CFG will be staged with the output, independently of this prefix.
        return executable, Path(example["config"])
    prefix = executable.parent.parent
    data = Path(os.environ.get("FEELPP_DATADIR", prefix / "share/feelpp/data"))
    cfg = data / Path(example["config"]).relative_to("/usr/share/feelpp/data")
    if cfg.is_file() and os.access(cfg, os.R_OK):
        return executable, cfg.resolve()
    return None


def _checksum(path: Path) -> str:
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(chunk)
    return checksum.hexdigest()


def _verify_sif(profile: Record) -> None:
    if _checksum(Path(profile["sif"])) != profile["sif_sha256"]:
        raise ValueError(
            f"{profile['sif']} differs from the release. Move it aside or use --runtime docker."
        )


def _local_sif(data: Record, profiles: list[str]) -> str | None:
    """Verify one shared image or search the release filenames in the working directory."""
    if shared := os.environ.get("FEELPP_SIF"):
        path = Path(shared).expanduser()
        if not path.is_file():
            raise ValueError("FEELPP_SIF must point to a readable release image.")
        digest = _checksum(path)
        for name in profiles:
            if digest == data["profiles"][name]["sif_sha256"]:
                return name
        raise ValueError("FEELPP_SIF does not match the selected release profiles.")
    invalid = None
    for name in profiles:
        entry = data["profiles"][name]
        if Path(entry["sif"]).is_file():
            try:
                _verify_sif(entry)
            except (OSError, ValueError) as error:
                invalid = error
                continue
            return name
    if invalid:
        raise invalid
    return None


def _docker_status(data: Record, profiles: list[str]) -> tuple[bool, str | None]:
    """Return engine availability and the first cached release profile, if any."""
    if not _probe(["docker", "info", "--format", "{{.ServerVersion}}"]):
        return False, None
    for name in profiles:
        image = data["registry"] + "@" + data["profiles"][name]["digest"]
        if _probe(["docker", "image", "inspect", "--format", "{{.Id}}", image]):
            return True, name
    return True, None


def select(
    data: Record,
    example: Record,
    runtime: str | None,
    profile: str | None,
    *,
    dry_run: bool = False,
    slurm: bool = False,
) -> tuple[str, str, bool]:
    """Probe local installations without installing packages or fetching images.

    Parameters
    ----------
    data, example
        Release catalog and selected example.
    runtime, profile
        Optional engine and distribution. Automatic selection prefers installed
        packages, verified SIF files, then cached Docker images.
    dry_run
        Permit previewing an explicit native target on a different host.
    slurm
        Restrict automatic selection to native packages and Apptainer.

    Returns
    -------
    tuple
        Engine, profile name and whether preparation can be skipped.

    Raises
    ------
    ValueError
        No compatible target exists or the selected SIF fails verification.

    """
    names = example["profiles"]
    if profile and profile not in names:
        raise ValueError(
            f"This example requires a profile with case data. Choose from {', '.join(names)}."
        )
    profiles = [profile] if profile else names
    host = _host_profile()
    if runtime == "native" and host not in profiles:
        if dry_run and profile:
            return "native", profile, False
        raise ValueError(
            f"Native execution requires a matching host ({', '.join(names)}). "
            "Choose Docker or Apptainer, or preview a target with --dry-run --profile noble."
        )
    if (
        runtime in (None, "native")
        and host in profiles
        and _native_ready(data["profiles"][host], example)
    ):
        return "native", host, True

    invalid_sif = None
    preview_sif = dry_run and (slurm or runtime == "apptainer")
    if runtime in (None, "apptainer") and (shutil.which("apptainer") or preview_sif):
        try:
            if name := _local_sif(data, profiles):
                return "apptainer", name, True
        except (OSError, ValueError) as error:
            invalid_sif = error

    docker_client = not slurm and runtime in (None, "docker") and shutil.which("docker") is not None
    docker_running = False
    if docker_client:
        docker_running, cached = _docker_status(data, profiles)
        if cached:
            return "docker", cached, True
    if invalid_sif:
        raise invalid_sif

    if not runtime:
        if docker_running:
            runtime = "docker"
        elif shutil.which("apptainer"):
            runtime = "apptainer"
        elif host in profiles:
            runtime = "native"
        elif slurm and dry_run:
            runtime = "apptainer"
        elif slurm:
            raise ValueError("Load native Feel++ or Apptainer for Slurm. Check 'fpp info'.")
        elif dry_run or docker_client:
            runtime = "docker"
        else:
            raise ValueError("Install Docker or Apptainer, or use supported Ubuntu or Debian.")
    if runtime == "docker" and docker_client and not docker_running and not dry_run:
        raise ValueError("Cannot reach the Docker engine. Check 'fpp info' and start Docker.")
    return runtime, host if host in profiles else profiles[0], False


def _directory_setting(text: str) -> str | None:
    """Find the global directory before the first named CFG section."""
    for line in text.splitlines():
        if line.lstrip().startswith("["):
            break
        key, _, value = line.partition("#")[0].partition("=")
        if key.strip() == "directory" and value.strip():
            return value.strip()
    return None


def _cfg_directory(path: Path) -> str:
    """Read the global directory from a packaged CFG."""
    if value := _directory_setting(path.read_text(encoding="utf-8")):
        return value
    raise ValueError(f"Missing global directory in {path}. Specify --output.")


def _study_inputs(example: Record, directory: Path | None) -> dict[str, bytes]:
    """Check the external catalog's output path against the exact verified CFG."""
    archive = example["input_archive"]
    inputs = _inputs.read(archive, directory)
    if "source" in archive:
        cfg = inputs[example["config"]].decode("utf-8")
        if _directory_setting(cfg) != example["directory"]:
            raise ValueError("Toolbox catalog directory differs from the study CFG.")
    return inputs


def _destination(example: Record, native: bool, output: Path | None) -> Path:
    if output is not None:
        return output.expanduser().absolute()
    # Pinned containers may be offline. Their directory is checked against the CFG in CI.
    directory = Path(_cfg_directory(Path(example["config"])) if native else example["directory"])
    if directory.is_absolute() or ".." in directory.parts or not directory.parts:
        raise ValueError("The case directory must be relative to feelppdb. Specify --output.")
    return Path.cwd() / "feelppdb" / directory


def commands(
    data: Record, example: Record, runtime: str, name: str, output: Path, *, slurm: bool = False
) -> tuple[list[str], list[str]]:
    """Construct argument vectors without executing shell text.

    Parameters
    ----------
    data, example
        Release catalog and selected case.
    runtime, name
        Selected engine and distribution profile.
    output
        Absolute host case directory, including the CFG subpath unless overridden.
    slurm
        Use an absolute image path that also works from the job directory.

    Returns
    -------
    tuple
        Preparation and launch arguments. Containers see the case folder at /results.

    Raises
    ------
    ValueError
        The output path cannot be represented by the selected runtime.

    """
    config = example["config"]
    options = example.get("options", [])
    if "input_archive" in example:
        root = output if runtime == "native" else Path("/results")
        inputs = root / "inputs"
        config = str(inputs / Path(config).name)
        options = [opt.replace("$cfgdir/", str(inputs) + "/") for opt in options]
    args = [*options, "--config-file", config, "--directory"]
    # The native expression compiler passes the case path through a shell.
    # Container solvers always see /results, regardless of the host path.
    if runtime == "native" and not all(c.isalnum() or c in "/._+-@%:,=" for c in str(output)):
        raise ValueError(
            "The native expression compiler needs a path without spaces or shell characters. "
            "Use --output with a simple path such as /work/user/beam-1."
        )
    if name == "module":
        return [], [example["program"], *args, str(output)]
    profile = data["profiles"][name]
    if runtime == "native":
        packages = [f"{pkg}={profile['package']}" for pkg in example["packages"]]
        options = example.get("native_options", {}).get(name, [])
        return (
            ["sudo", "apt", "install", *packages],
            ["/usr/bin/" + example["program"], *options, *args, str(output)],
        )
    if any(c in str(output) for c in ",:\n"):
        raise ValueError("Use a folder without commas, colons or newlines for container runs.")
    bind = str(output) + ":/results"
    solver = [example["program"], *args, "/results"]
    if runtime == "apptainer":
        uri = "oras://" + data["registry"] + ":" + profile["sif_tag"]
        sif = Path(os.environ.get("FEELPP_SIF") or profile["sif"]).expanduser()
        image = str(sif.absolute() if slurm else sif)
        return (
            ["apptainer", "pull", image, uri],
            ["apptainer", "exec", "--cleanenv", "--bind", bind, image, *solver],
        )
    image = data["registry"] + "@" + profile["digest"]
    return (
        ["docker", "pull", image],
        [
            "docker",
            "run",
            "--rm",
            "--pull=never",
            "--user",
            f"{os.getuid()}:{os.getgid()}",
            "--env",
            "HOME=/results",
            "--volume",
            bind,
            "--workdir",
            "/results",
            image,
            *solver,
        ],
    )


def _execute(
    command: list[str], *, verbose: bool, check: bool
) -> subprocess.CompletedProcess[bytes]:
    """Trace the exact argument vector before executing it without a shell."""
    if verbose:
        print(shlex.join(command), file=sys.stderr, flush=True)
    return subprocess.run(command, check=check)


def _prepare(engine: str, profile: Record, prepare: list[str], *, verbose: bool) -> bool:
    if engine == "native":
        print("After adding the Feel++ APT repository, update the index and install the packages.")
        print("sudo apt update")
        print(shlex.join(prepare))
        return False
    if not shutil.which(engine):
        raise ValueError(f"Install {engine} or omit --runtime to use an available installation.")
    size = profile["sif_bytes" if engine == "apptainer" else "bytes"]
    print(f"The {engine} image requires a download of {size / 1e9:.1f} GB.")
    if not sys.stdin.isatty():
        print(shlex.join(prepare))
        return False
    if input("Download the image and run the example? [y/N] ").strip().lower() not in ("y", "yes"):
        return False
    _execute(prepare, verbose=verbose, check=True)
    if engine == "apptainer":
        _verify_sif(profile)
    return True


def _container_status(data: Record, profiles: list[str]) -> tuple[str, str]:
    """Inspect one set of compatible images without downloading anything."""
    docker = "not found"
    if shutil.which("docker"):
        running, cached = _docker_status(data, profiles)
        if running:
            docker = f"ready ({cached} cached)" if cached else "running, image download needed"
        else:
            docker = "client found, engine unavailable"

    apptainer = "not found"
    if shutil.which("apptainer"):
        try:
            name = _local_sif(data, profiles)
            apptainer = f"ready ({name} verified)" if name else "found, SIF needed"
        except (OSError, ValueError) as error:
            apptainer = f"unusable image ({error})"
    return docker, apptainer


def _info(data: Record, *, pinned: bool = False) -> None:
    """Report local tools and usable case data without starting a solver or a job."""
    host = _host_profile()
    containers: dict[tuple[str, ...], tuple[str, str]] = {}
    print(f"Feel++ {data['release']} | local checks")
    for key, example in data["examples"].items():
        print(key)
        if "input_archive" in example:
            print("  Inputs      verified on launch from Girder or --inputs DIR")
        if host in example["profiles"] and _native_ready(data["profiles"][host], example):
            native = f"ready ({host} packages)"
        elif not pinned and (paths := _module_paths(example)):
            files = "solver" if "input_archive" in example else "solver and CFG"
            native = f"{paths[0]} ({files} found, check version, use --runtime native)"
        elif shutil.which(example["program"]):
            native = "solver found, check the package version and case data"
            if pinned:
                native += " (release selection requires matching system packages)"
        else:
            native = "solver not found"
        print(f"  Native      {native}")

        # A SIF may be several GB. Verify it once per profile set in this report.
        profiles = tuple(example["profiles"])
        if profiles not in containers:
            containers[profiles] = _container_status(data, list(profiles))
        docker, apptainer = containers[profiles]
        print(f"  Docker      {docker}")
        print(f"  Apptainer   {apptainer}")
    print(f"  Slurm       {_slurm.status()}")


def run(data: Record, args: argparse.Namespace) -> int:
    """Preview a case or reserve its directory and launch the solver.

    Parameters
    ----------
    data, args
        Release catalog and parsed run arguments, including an optional output path.
        Verbose runs print the pull and launch commands to stderr before execution.

    Returns
    -------
    int
        Launch or submission status, zero for a preview or two for incomplete setup.
        An accepted batch submission can still fail later on a compute node.

    Raises
    ------
    ValueError
        Unsupported case, invalid image or occupied output directory.
    OSError, subprocess.CalledProcessError
        Filesystem access or image preparation failed.

    """
    key = f"{args.toolbox} {args.case}"
    example = _external.resolve(data, args.toolbox, args.case, args.catalog)
    archive = example.get("input_archive")
    if args.inputs is not None and not archive:
        raise ValueError("This example uses its installed CFG. Omit --inputs.")
    request = _slurm.Request.from_args(args)
    # A user-loaded module can have a different prefix and an unverified version.
    # Require explicit native selection before choosing it over a pinned release.
    use_module = args.runtime == "native" and not args.profile and not args.release
    paths = _module_paths(example) if use_module else None
    if paths:
        engine, name, ready = "native", "module", True
        example = {**example, "program": str(paths[0]), "config": str(paths[1])}
    else:
        engine, name, ready = select(
            data, example, args.runtime, args.profile, dry_run=args.dry_run, slurm=bool(request)
        )
    folder = _destination(example, engine == "native" and ready and not archive, args.output)
    prepare, launch = commands(data, example, engine, name, folder, slurm=bool(request))
    if request:
        launch = request.wrap(launch, folder)
    if args.dry_run:
        if archive:
            source = args.inputs or archive.get("source")
            if isinstance(source, Path):
                _study_inputs(example, args.inputs)
            if source is None:
                source = f"Girder file {archive['file']}"
            print(f"# Stage verified inputs from {source} under {folder / 'inputs'}")
        if not ready:
            if engine == "native":
                print("sudo apt update")
            print(shlex.join(prepare))
        print(shlex.join(["mkdir", "-p", str(folder.parent)]) + " &&")
        print(shlex.join(["mkdir", str(folder)]) + " &&")
        print(shlex.join(launch))
        return 0

    occupied = f"Cannot reserve {folder}. Use --output with a new directory."
    if folder.is_symlink() or folder.exists():
        raise ValueError(occupied)
    if not ready and not _prepare(engine, data["profiles"][name], prepare, verbose=args.verbose):
        return 2

    # A concurrent run may have claimed this case while we were downloading.
    if args.output is None and not folder.resolve().is_relative_to(Path.cwd() / "feelppdb"):
        raise ValueError("The case path leaves feelppdb. Choose a new directory with --output.")
    inputs = _study_inputs(example, args.inputs) if archive else {}
    try:
        folder.mkdir(parents=True, exist_ok=False)
    except FileExistsError as error:
        raise ValueError(occupied) from error
    if inputs:
        # Keep inputs available for asynchronous Slurm jobs and later inspection.
        (folder / "inputs").mkdir()
        for filename, contents in inputs.items():
            with (folder / "inputs" / filename).open("xb") as stream:
                stream.write(contents)
    action = "Submitting" if request and request.client == "sbatch" else "Running"
    print(f"{action} {key} with {engine} on {name}. Results in {folder}", flush=True)
    return _execute(launch, verbose=args.verbose, check=False).returncode


def _invocation(args: argparse.Namespace) -> str:
    """Keep the solver selection when a user copies a list or scan result."""
    return f"fpp --release {args.release}" if args.release else "fpp"


def _list_examples(data: Record, args: argparse.Namespace) -> None:
    saved = _index.saved(args.toolbox) if args.all else []
    examples = data["examples"]
    if args.online or args.catalog is not None:
        examples = examples | _external.load(data, args.catalog)
    keys = [key for key in examples if not args.toolbox or key.split()[0] == args.toolbox]
    for key in keys:
        print(f"{_invocation(args)} run {key}")
    if not keys:
        print(f"No commands for {args.toolbox} in the selected catalogs.")
    for case in saved:
        print(f"Saved CFG  {case.model}  {case.key}  ({case.origin})")


def _scan(data: Record, args: argparse.Namespace) -> None:
    cases = _discovery.scan(
        args.toolbox,
        feelpp=args.feelpp,
        toolbox=args.manual,
        online=args.online,
        commit=data["commit"],
    )
    snapshots = {(c.origin, c.key): c.fingerprint for c in _index.saved(args.toolbox)}
    if args.add is not None:
        added = _index.add(cases, args.add)
        snapshots[added.origin, added.key] = added.fingerprint
        print(
            f"Saved {added.key}. See '{_invocation(args)} list {args.toolbox} --all'.",
            file=sys.stderr,
        )

    # A matching path does not prove that the local inputs match the installed case.
    commands_by_path: dict[tuple[str, str], list[str]] = {}
    for key, example in data["examples"].items():
        repo = "toolbox" if "input_archive" in example else "feelpp"
        cfg = example["config"].removeprefix("/usr/share/feelpp/data/testcases/")
        commands_by_path.setdefault((repo, cfg), []).append(f"{_invocation(args)} run {key}")
    rows = []
    for case in cases:
        matches = commands_by_path.get((case.repo, case.cfg), [])
        status = "catalog-path" if matches else "candidate"
        if (
            data["release"] == "v0.112.0"
            and case.cfg == "toolboxes/solid/cases/point-force/point_force.cfg"
        ):
            status = "diagnostic"
        previous = snapshots.get((case.origin, case.key))
        state = None
        if previous is not None:
            state = "saved" if previous == case.fingerprint else "changed"
        rows.append(dict(asdict(case), key=case.key, status=status, index=state, commands=matches))
    if args.json:
        print(json.dumps(rows, indent=2))
        return
    for row in rows:
        label = f"  [{row['index']}]" if row["index"] else ""
        print(f"{row['status']:13} {row['key']}{label}")
        for command in row["commands"]:
            print(f"              {command}")
    print(f"\n{len(rows)} CFG files. Commands use catalog inputs, independent of local edits.")


def main(argv: list[str] | None = None) -> int:
    """Inspect tools, discover inputs, export the catalog or run a packaged simulation.

    Parameters
    ----------
    argv
        Arguments without the program name. Defaults to the process arguments.

    Returns
    -------
    int
        Zero for informational commands or the status returned by run.

    Raises
    ------
    SystemExit
        Argument errors and launch failures exit with status two.

    """
    # Resolve the release before building the list of available runtime profiles.
    # Accept the option on either side of the command, including toolbox aliases.
    parser = argparse.ArgumentParser(
        prog="fpp",
        description="Run examples supplied with Feel++.",
        add_help=False,
        allow_abbrev=False,
    )
    parser.add_argument(
        "--release",
        action="append",
        type=lambda s: s.removeprefix("v"),
        choices=RELEASES,
        help=f"select a bundled Feel++ version (default: {DEFAULT_RELEASE})",
    )
    selection, argv = parser.parse_known_args(argv)
    if selection.release and len(selection.release) > 1:
        parser.error("Choose a single --release for this command.")
    release = selection.release[0] if selection.release else None
    data = catalog(release) if release else catalog()
    parser.add_argument("-h", "--help", action="help", help="show this help message and exit")
    commands_parser = parser.add_subparsers(dest="action", required=True)
    models = ", ".join(_discovery.TOOLBOXES)
    listing = commands_parser.add_parser("list", help="list packaged commands by toolbox")
    listing.add_argument(
        "toolbox", nargs="?", metavar="TOOLBOX", choices=_discovery.TOOLBOXES, help=models
    )
    listing.add_argument("--all", action="store_true", help="also show locally saved CFG files")
    source = listing.add_mutually_exclusive_group()
    source.add_argument(
        "--online", action="store_true", help="include the published Toolbox studies"
    )
    source.add_argument(
        "--catalog", type=Path, metavar="FILE", help="include a local Toolbox catalog"
    )
    scan = commands_parser.add_parser(
        "scan",
        allow_abbrev=False,
        help="discover example inputs, e.g. 'fpp solid scan'",
        description="Find CFG files in a checkout or installed data without running them.",
        epilog="Try 'fpp solid scan --online' or 'fpp scan solid --toolbox ./toolbox'.",
    )
    scan.add_argument("toolbox", metavar="TOOLBOX", choices=_discovery.TOOLBOXES, help=models)
    scan.add_argument("--feelpp", type=Path, metavar="DIR", help="local feelpp/feelpp checkout")
    scan.add_argument(
        "--toolbox", dest="manual", type=Path, metavar="DIR", help="local feelpp/toolbox checkout"
    )
    scan.add_argument("--online", action="store_true", help="read both pinned GitHub trees with gh")
    scan.add_argument(
        "--add", metavar="KEY", help="save a displayed key or unique CFG stem locally"
    )
    scan.add_argument("--json", action="store_true", help="print paths, origins and input hashes")
    commands_parser.add_parser("info", help="check local runtimes, case data and Slurm clients")
    commands_parser.add_parser("catalog", help="print the release catalog as JSON")
    launch = commands_parser.add_parser(
        "run",
        help="run a case, e.g. 'fpp run solid cantilever'",
        epilog="Use 'fpp --release VERSION run ...' to select a solver. See 'fpp --help'.",
    )
    launch.add_argument("toolbox")
    launch.add_argument("case")
    launch.add_argument(
        "--catalog",
        type=Path,
        metavar="FILE",
        help="read a local Toolbox catalog instead of the website",
    )
    launch.add_argument(
        "--inputs",
        type=Path,
        metavar="DIR",
        help="verify a local copy of the selected study inputs instead of downloading them",
    )
    launch.add_argument(
        "--output",
        type=Path,
        metavar="DIR",
        help="new case directory (default: ./feelppdb/<directory from the CFG>)",
    )
    launch.add_argument(
        "--dry-run", action="store_true", help="preview commands without fetching inputs or images"
    )
    launch.add_argument(
        "-v", "--verbose", action="store_true", help="show each pull or launch command as it runs"
    )
    launch.add_argument(
        "--runtime", choices=["native", "docker", "apptainer"], help="override automatic detection"
    )
    launch.add_argument("--profile", choices=data["profiles"], help="choose the distribution")
    _slurm.add_options(launch)
    if len(argv) >= 2 and argv[0] in _discovery.TOOLBOXES and argv[1] in ("scan", "list"):
        argv = [argv[1], argv[0], *argv[2:]]
    args = parser.parse_args(argv)
    args.release = release
    if args.action == "info":
        _info(data, pinned=bool(release))
        return 0
    if args.action == "catalog":
        print(json.dumps(data, indent=2))
        return 0
    try:
        if args.action == "list":
            _list_examples(data, args)
            return 0
        if args.action == "scan":
            _scan(data, args)
            return 0
        return run(data, args)
    except (OSError, ValueError, EOFError, subprocess.CalledProcessError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    sys.exit(main())
