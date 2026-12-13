"""Launch a bundled example using an installed package or a local container."""

from __future__ import annotations

import argparse
import hashlib
from importlib.resources import files
import json
import os
from pathlib import Path
import platform
import shlex
import shutil
import subprocess
import sys


def catalog() -> dict:
    return json.loads(files("feelpp.simulate").joinpath("release.json").read_text(encoding="utf-8"))


def _probe(argv: list[str]) -> str:
    try:
        return subprocess.check_output(
            argv, text=True, stderr=subprocess.DEVNULL, timeout=5
        ).strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def _host_profile() -> str | None:
    try:
        return platform.freedesktop_os_release().get("VERSION_CODENAME")
    except OSError:
        return None


def _native_ready(profile: dict, example: dict) -> bool:
    if not os.access(Path("/usr/bin") / example["program"], os.X_OK):
        return False
    if not Path(example["config"]).is_file():
        return False
    installed = _probe([
        "dpkg-query", "-W", r"-f=${db:Status-Status} ${Version}\n", *example["packages"]
    ])
    return installed.splitlines() == ["installed " + profile["package"]] * len(example["packages"])


def select(data: dict, example: dict, runtime: str | None, profile: str | None, *,
           dry_run: bool = False) -> tuple[str, str, bool]:
    """Prefer a ready local runtime over any setup or download."""
    names = example["profiles"]
    if profile and profile not in names:
        raise ValueError(f"This example needs the Solid toolbox and its data. Choose from {', '.join(names)}.")
    profiles = [profile] if profile else names
    host = _host_profile()
    if runtime == "native" and profile and host and profile != host:
        raise ValueError(f"The native installation uses {host}. Omit --profile or choose a container.")
    if runtime in (None, "native") and host in profiles:
        if _native_ready(data["profiles"][host], example):
            return "native", host, True

    for engine in ("apptainer", "docker"):
        if (runtime and runtime != engine) or not shutil.which(engine):
            continue
        for name in profiles:
            entry = data["profiles"][name]
            if engine == "apptainer" and Path(entry["sif"]).is_file():
                return engine, name, True
            if engine == "docker":
                image = data["registry"] + "@" + entry["digest"]
                if _probe(["docker", "image", "inspect", "--format", "{{.Id}}", image]):
                    return engine, name, True

    if not runtime:
        if shutil.which("docker"):
            runtime = "docker"
        elif shutil.which("apptainer"):
            runtime = "apptainer"
        elif host in profiles:
            runtime = "native"
        elif dry_run:
            runtime = "docker"
        else:
            raise ValueError("Install Docker or Apptainer, or use a supported Ubuntu or Debian system.")
    return runtime, host if host in profiles else profiles[0], False


def commands(data: dict, example: dict, runtime: str, name: str, output: Path) -> tuple[list[str], list[str]]:
    """Construct argument vectors. Never evaluate shell text from examples."""
    profile = data["profiles"][name]
    args = ["--config-file", example["config"], "--directory"]
    if runtime == "native":
        packages = [f"{pkg}={profile['package']}" for pkg in example["packages"]]
        return (["sudo", "apt", "install", *packages],
                ["/usr/bin/" + example["program"], *args, str(output)])
    if any(c in str(output) for c in ",:\n"):
        raise ValueError("Use a folder without commas, colons or newlines for container runs.")
    bind = str(output) + ":/results"
    solver = [example["program"], *args, "/results"]
    if runtime == "apptainer":
        uri = "oras://" + data["registry"] + ":" + profile["sif_tag"]
        return (["apptainer", "pull", profile["sif"], uri],
                ["apptainer", "exec", "--cleanenv", "--bind", bind, profile["sif"], *solver])
    image = data["registry"] + "@" + profile["digest"]
    return (["docker", "pull", image],
            ["docker", "run", "--rm", "--pull=never", "--user", f"{os.getuid()}:{os.getgid()}",
             "--env", "HOME=/results", "--volume", bind, "--workdir", "/results", image, *solver])


def _verify_sif(profile: dict) -> None:
    checksum = hashlib.sha256()
    with Path(profile["sif"]).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(chunk)
    if checksum.hexdigest() != profile["sif_sha256"]:
        raise ValueError("The local SIF differs from the release. Move it aside and fetch the correct image.")


def run(data: dict, args: argparse.Namespace) -> int:
    key = f"{args.toolbox} {args.case}"
    if key not in data["examples"]:
        raise ValueError("Unknown example. Run 'fpp list' to see available cases.")
    example = data["examples"][key]
    engine, name, ready = select(data, example, args.runtime, args.profile, dry_run=args.dry_run)
    profile = data["profiles"][name]
    folder = Path.cwd() / "results" / args.case
    prepare, launch = commands(data, example, engine, name, folder)
    if args.dry_run:
        if not ready:
            print(shlex.join(prepare))
        print(shlex.join(["mkdir", "-p", str(folder)]))
        print(shlex.join(launch))
        return 0
    if folder.parent.is_symlink() or folder.is_symlink() or (folder.exists() and any(folder.iterdir())):
        raise ValueError(f"Choose a fresh working folder to avoid overwriting {folder}.")
    if not ready:
        if engine == "native":
            print("After adding the Feel++ APT repository, install the example packages and try again.")
            print(shlex.join(prepare))
            return 2
        if not shutil.which(engine):
            raise ValueError(f"Install {engine} or omit --runtime to use an available installation.")
        size = profile["sif_bytes" if engine == "apptainer" else "bytes"]
        print(f"The {engine} image for {name} requires a download of {size / 1e9:.1f} GB.")
        if not sys.stdin.isatty():
            print(shlex.join(prepare))
            return 2
        if input("Download the image and run the example? [y/N] ").strip().lower() not in ("y", "yes"):
            return 2
        subprocess.run(prepare, check=True)
    if engine == "apptainer":
        _verify_sif(profile)
    folder.mkdir(parents=True, exist_ok=True)
    print(f"Running {key} with {engine} on {name}. Results in {folder}", flush=True)
    return subprocess.run(launch, check=False).returncode


def main(argv: list[str] | None = None) -> int:
    data = catalog()
    parser = argparse.ArgumentParser(prog="fpp", description="Run examples supplied with Feel++.")
    commands_parser = parser.add_subparsers(dest="action", required=True)
    commands_parser.add_parser("list", help="list example commands")
    commands_parser.add_parser("catalog", help="print the release catalog as JSON")
    launch = commands_parser.add_parser("run", help="run a case, for example 'fpp run solid cantilever'")
    launch.add_argument("toolbox")
    launch.add_argument("case")
    launch.add_argument("--dry-run", action="store_true", help="print commands without downloading or running")
    launch.add_argument("--runtime", choices=["native", "docker", "apptainer"], help="override automatic detection")
    launch.add_argument("--profile", choices=data["profiles"], help="choose the distribution")
    args = parser.parse_args(argv)
    if args.action == "list":
        for key in data["examples"]:
            print("fpp run " + key)
        return 0
    if args.action == "catalog":
        print(json.dumps(data, indent=2))
        return 0
    try:
        return run(data, args)
    except (OSError, ValueError, EOFError, subprocess.CalledProcessError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    sys.exit(main())
