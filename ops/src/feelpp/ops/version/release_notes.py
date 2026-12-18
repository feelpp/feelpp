# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Build the installation guide for a Feel++ GitHub release."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .models import ContainerAvailabilityCheck, PackageAvailabilityCheck

GENERATED_NOTES_UNAVAILABLE = "* GitHub-generated release notes preview unavailable."


@dataclass(frozen=True)
class SpackRecipe:
    """A source environment with matching configure and build presets at the release tag."""

    platform: str
    environment: str
    preset: str
    manifest_url: str

    def instructions(self) -> str:
        """Show the commands for this platform in a collapsible GitHub section."""
        mac = self.platform == "macOS"
        setup = "Check the compiler paths and install Homebrew OpenBLAS first.\n\n" if mac else ""
        install = "spack install" + (" -j4 -p2 --fail-fast --show-log-on-error" if mac else "")
        activate = f'fpp-spack activate {self.environment} --repo-root "$PWD"'
        return f"""<details>
<summary>Build on {self.platform}</summary>

{setup}```sh
eval "$(uv run --project ops --locked --python 3.11 {activate})"
{install}
cmake --preset {self.preset}
cmake --build --preset {self.preset} --parallel 4
```

</details>"""


def _preset_names(rows: object) -> set[str]:
    """Collect valid names without letting a malformed entry hide adjacent presets."""
    if not isinstance(rows, list):
        return set()
    return {
        row["name"] for row in rows if isinstance(row, dict) and isinstance(row.get("name"), str)
    }


def spack_recipes(repo_root: Path, repo_slug: str, tag: str) -> tuple[SpackRecipe, ...]:
    """List supported native builds present in the checkout, independently of OCI checks.

    Skip malformed rows and omit platforms without both presets and a manifest.
    Unreadable catalogs or non-list preset collections yield no Spack recipes.
    """
    try:
        catalog = json.loads((repo_root / "CMakePresets.json").read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return ()
    if not isinstance(catalog, dict):
        return ()
    configure = _preset_names(catalog.get("configurePresets"))
    build = _preset_names(catalog.get("buildPresets"))
    recipes = []
    for platform, environment, preset in (
        ("macOS", "openmpi-macosx", "release-clang-spack-macosx"),
        ("Linux", "openmpi5", "release-clang-spack-cpu-openmpi5"),
    ):
        manifest = f"packaging/spack/environments/cpu/{environment}/spack.yaml"
        if preset in configure and preset in build and (repo_root / manifest).is_file():
            url = f"https://github.com/{repo_slug}/blob/{tag}/{manifest}"
            recipes.append(SpackRecipe(platform, environment, preset, url))
    return tuple(recipes)


def _spack_notes(recipes: tuple[SpackRecipe, ...]) -> str:
    """Explain how to build Feel++ from the full checkout after installing dependencies."""
    rows = [
        "### Spack",
        "",
        (
            "Spack installs the dependencies. CMake builds Feel++ from this release's full "
            "checkout with submodules. Start in the repository root with Spack and uv available."
        ),
        "",
        "| Platform | Spack environment | CMake preset |",
        "| --- | --- | --- |",
    ]
    for recipe in recipes:
        link = f"[{recipe.environment}]({recipe.manifest_url})"
        rows.append(f"| {recipe.platform} | {link} | `{recipe.preset}` |")
    for recipe in recipes:
        rows.extend(["", recipe.instructions()])
    return "\n".join(rows)


def homebrew_notes(tag: str, archive: str, checksum: str, digest: str) -> str:
    """Link the verified core archive and sidecar without assuming the tap has shipped."""
    repo = "https://github.com/feelpp/feelpp"
    assets = f"{repo}/releases/download/{tag}"
    guide = f"{repo}/blob/{tag}/packaging/homebrew/core.md#check-the-archive-offline"
    return f"""### Homebrew

**macOS on Apple Silicon · C++ core**

The [Feel++ tap](https://github.com/feelpp/homebrew-tap) builds the library, headers,
CMake package, tools and mesh data from source. Python bindings, Toolboxes and model
order reduction are outside the scope of this recipe.

For this exact version, download [`{archive}`]({assets}/{archive}) and
[`{checksum}`]({assets}/{checksum}). Verify the archive before extracting it.

```sh
shasum -a 256 -c {checksum}
tar -xzf {archive}
```

SHA-256 `{digest}`

Follow the [standalone build instructions]({guide}) to configure and install the core.

<details>
<summary>Install with Homebrew once the tap lists {tag.removeprefix("v")}</summary>

```sh
brew tap feelpp/tap
brew trust --formula feelpp/tap/feelpp
brew install feelpp/tap/feelpp
brew test feelpp/tap/feelpp
```

Skip the trust command on older versions of Homebrew that lack it. The test compiles
a CMake consumer and checks unit-square integrals on one and two MPI ranks.

</details>"""


def packaging_notes(
    checks: tuple[PackageAvailabilityCheck, ...],
    metadata: dict[str, dict[str, str]],
    channel: str,
    omitted: list[str],
) -> str:
    """Group suites only when all their verified package names and versions match."""
    by_dist: dict[str, list[PackageAvailabilityCheck]] = {}
    for check in sorted(checks, key=lambda item: (item.flavor, item.dist)):
        by_dist.setdefault(check.dist, []).append(check)
    if not by_dist:
        return ""

    lines = [
        "## Packaging",
        "",
        (
            f"Use the `{channel}` channel in the [APT setup guide]"
            "(https://docs.feelpp.org/user/latest/install/get.html) with the suite for your system."
        ),
        "",
        "| Distribution | Suite | APT repository | Version |",
        "| --- | --- | --- | --- |",
    ]
    groups: dict[tuple[str, ...], list[str]] = {}
    for dist, packages in by_dist.items():
        first = packages[0]
        version = metadata.get(dist, {}).get("version", "")
        distribution = f"{first.flavor.capitalize()} {version}".strip()
        url = first.url.partition("/dists/")[0]
        lines.append(f"| {distribution} | `{dist}` | `{url}` | `{first.expected_version}` |")
        versions = {(p.package_name, p.expected_version) for p in packages}
        pins = tuple(f"{name}={version}" for name, version in sorted(versions))
        groups.setdefault(pins, []).append(dist)
    if omitted:
        lines.extend(["", f"This release omits {', '.join(omitted)}."])
    for pins, suites in groups.items():
        if len(groups) > 1:
            lines.extend(["", f"### {', '.join(suites)}"])
        for python in (False, True):
            selection = [pin for pin in pins if pin.startswith("python3-") == python]
            if selection:
                label = "Python modules" if python else "C++ development"
                lines.extend(
                    [
                        "",
                        f"**{label}**",
                        "",
                        "```sh",
                        "sudo apt update",
                        f"sudo apt install {' '.join(selection)}",
                        "```",
                    ]
                )
    return "\n".join(lines)


def container_notes(checks: tuple[ContainerAvailabilityCheck, ...]) -> str:
    """Render each selected registry reference without reconstructing tags.

    Raises
    ------
    ValueError
        A check has no verified reference among its candidates.
    """
    if not checks:
        return ""
    lines = ["## Containers", "", "These images target **Linux x86-64**."]
    for kind, title in (("docker", "Docker"), ("apptainer", "Apptainer")):
        selected = [c for c in checks if c.artifact_type == kind]
        if not selected:
            continue
        lines.extend(["", f"### {title}"])
        for index, check in enumerate(selected):
            ref = check.verified_ref
            if not ref or ref not in check.candidate_refs:
                raise ValueError(f"Unverified {title} reference for {check.dist}")
            if index:
                lines.extend(["", "<details>", f"<summary>{check.dist}</summary>"])
            elif len(selected) > 1:
                lines.extend(["", f"**{check.dist}**"])
            if check.dist.startswith("spack:"):
                lines.extend(["", "This is a rolling image tag for the full Spack build."])
            lines.extend(["", "```sh"])
            if kind == "docker":
                lines.extend([f"docker pull {ref}", f"docker run --rm -it {ref}"])
            else:
                filename = f"feelpp-{check.dist}.sif"
                lines.extend(
                    [
                        f"apptainer pull {filename} oras://{ref}",
                        f"apptainer shell {filename}",
                    ]
                )
            lines.append("```")
            if index:
                lines.extend(["", "</details>"])
    return "\n".join(lines)


@dataclass(frozen=True)
class InstallationNotes:
    """Installation sections collected before and after the private tap check."""

    packaging: str = ""
    distributions: tuple[str, ...] = ()
    spack: tuple[SpackRecipe, ...] = ()
    homebrew: str = ""
    containers: str = ""

    def render(self) -> str:
        """Include only available methods and link each choice to a visible heading."""
        rows = [
            "| How do you want to use Feel++? | Choose | Platforms |",
            "| --- | --- | --- |",
        ]
        sections = []
        if self.packaging:
            distros = " and ".join(self.distributions) or "APT"
            rows.append(
                f"| Install prebuilt packages | [Packaging](#packaging) · {distros} "
                "| Linux x86-64 |"
            )
            sections.append(self.packaging)
        if self.homebrew or self.spack:
            names = []
            platforms = []
            recipes = ["## Recipes"]
            if self.homebrew:
                names.append("Homebrew")
                platforms.append("macOS")
                recipes.append(self.homebrew)
            if self.spack:
                names.append("Spack")
                platforms.extend(recipe.platform for recipe in self.spack)
                recipes.append(_spack_notes(self.spack))
            systems = " and ".join(dict.fromkeys(platforms))
            methods = " and ".join(names)
            rows.append(f"| Build from source | [Recipes](#recipes) · {methods} | {systems} |")
            sections.append("\n\n".join(recipes))
        if self.containers:
            rows.append(
                "| Run a prebuilt image | [Containers](#containers) · Docker and Apptainer "
                "| Linux x86-64 |"
            )
            sections.append(self.containers)
        return "\n\n".join(["\n".join(rows), *sections]) if sections else ""
