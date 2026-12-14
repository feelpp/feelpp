"""Read package metadata and select an ordered build for one distribution."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib  # type: ignore[no-redef]


SKIP_TEXT_TO_COMPONENT = {
    "skip feelpp": "feelpp",
    "skip toolboxes": "feelpp-toolboxes",
    "skip mor": "feelpp-mor",
}


@dataclass(frozen=True)
class ComponentSpec:
    """Describe a component's build targets, dependencies and Debian version.

    An empty ``distros`` tuple allows every distribution. A distribution can
    override the default revision without changing the upstream version.
    """

    name: str
    distros: tuple[str, ...]
    dependencies: tuple[str, ...]
    python_packages: tuple[str, ...]
    publish: bool
    package_revision: str = "1"
    package_epoch: str | None = None
    package_revision_by_dist: dict[str, str] | None = None

    def as_dict(self) -> dict[str, object]:
        """Return a JSON-ready copy with fresh lists and a revision mapping."""
        return {
            "name": self.name,
            "distros": list(self.distros),
            "dependencies": list(self.dependencies),
            "python_packages": list(self.python_packages),
            "publish": self.publish,
            "package_revision": self.package_revision,
            "package_epoch": self.package_epoch,
            "package_revision_by_dist": dict(self.package_revision_by_dist or {}),
        }

    def revision_for_dist(self, dist: str) -> str:
        """Return the revision override for ``dist`` or the component default."""
        overrides = self.package_revision_by_dist or {}
        return str(overrides.get(dist, self.package_revision))

    def package_version(self, upstream: str, dist: str) -> str:
        """Format the Debian version for an upstream release and distribution.

        Parameters
        ----------
        upstream : str
            Upstream version without the Debian epoch or revision.
        dist : str
            Distribution codename used to look up the package revision.

        Returns
        -------
        str
            Version in ``[epoch:]upstream-revision`` form.
        """
        prefix = f"{self.package_epoch}:" if self.package_epoch else ""
        return f"{prefix}{upstream}-{self.revision_for_dist(dist)}"


@dataclass(frozen=True)
class Manifest:
    """Store the source path, manifest version, default order and named components."""

    path: Path
    version: int
    default_components: tuple[str, ...]
    components: dict[str, ComponentSpec]


@dataclass(frozen=True)
class SkipSelection:
    """List excluded components and whether the caller asked to skip publication.

    A true ``publish`` flag here disables publication in the resulting build plan.
    """

    components: frozenset[str]
    publish: bool


@dataclass(frozen=True)
class BuildPlan:
    """Record the selected components in build order and the publication decision."""

    dist: str
    components: tuple[ComponentSpec, ...]
    skipped_components: tuple[str, ...]
    publish_enabled: bool
    skip_text: str

    def as_dict(self) -> dict[str, object]:
        """Return a JSON-ready copy with components in execution order."""
        return {
            "dist": self.dist,
            "components": [component.as_dict() for component in self.components],
            "skipped_components": list(self.skipped_components),
            "publish_enabled": self.publish_enabled,
            "skip_text": self.skip_text,
        }


def load_manifest(path: Path) -> Manifest:
    """Read the packaging manifest without selecting a target distribution.

    Parameters
    ----------
    path : pathlib.Path
        UTF-8 TOML file containing component definitions and their default order.

    Returns
    -------
    Manifest
        Components keyed by name, with revision and epoch values stored as strings
        when present. An omitted manifest version defaults to 1.

    Raises
    ------
    OSError
        The manifest cannot be read.
    ValueError
        TOML parsing fails or the manifest version cannot be converted to an integer.
    """
    data = tomllib.loads(path.read_text(encoding="utf-8"))
    components_data = data.get("components", {})
    components: dict[str, ComponentSpec] = {}
    for name, component in components_data.items():
        components[name] = ComponentSpec(
            name=name,
            distros=tuple(component.get("distros", ())),
            dependencies=tuple(component.get("dependencies", ())),
            python_packages=tuple(component.get("python_packages", ())),
            publish=bool(component.get("publish", True)),
            package_revision=str(component.get("package_revision", "1")),
            package_epoch=(
                str(component["package_epoch"])
                if component.get("package_epoch") is not None
                else None
            ),
            package_revision_by_dist=(
                {
                    str(dist): str(revision)
                    for dist, revision in component.get(
                        "package_revision_by_dist", {}
                    ).items()
                }
                if component.get("package_revision_by_dist")
                else {}
            ),
        )
    return Manifest(
        path=path,
        version=int(data.get("version", 1)),
        default_components=tuple(data.get("default_components", ())),
        components=components,
    )


def parse_skip_text(text: str | None) -> SkipSelection:
    """Find case-insensitive skip phrases in free-form text.

    Parameters
    ----------
    text : str or None
        Message to scan for substrings such as ``skip toolboxes`` or ``skip publish``.
        An empty message or ``None`` skips nothing.

    Returns
    -------
    SkipSelection
        Matching component names and the request to suppress publication.
    """
    normalized = (text or "").lower()
    components = {
        component
        for token, component in SKIP_TEXT_TO_COMPONENT.items()
        if token in normalized
    }
    return SkipSelection(
        components=frozenset(components), publish="skip publish" in normalized
    )


def build_plan(
    manifest: Manifest,
    *,
    dist: str,
    requested_components: list[str] | None = None,
    skipped_components: set[str] | None = None,
    skip_text: str | None = None,
    publish: bool = False,
) -> BuildPlan:
    """Select components in request order without expanding their dependencies.

    Parameters
    ----------
    manifest : Manifest
        Component definitions and default build order.
    dist : str
        Target distribution codename.
    requested_components : list of str, optional
        Ordered component names. An empty or omitted list uses the manifest defaults.
    skipped_components : set of str, optional
        Explicit exclusions, combined with the exclusions in ``skip_text``.
    skip_text : str, optional
        Free-form message interpreted by ``parse_skip_text``.
    publish : bool, optional
        Request publication unless the message contains ``skip publish``.
        Defaults to false.

    Returns
    -------
    BuildPlan
        Selected components, sorted exclusions and the publication decision.
        Creating the plan performs no builds or uploads.

    Raises
    ------
    ValueError
        A requested name is unknown, even if skipped, or a selected component
        does not support the target distribution.
    """
    skip_selection = parse_skip_text(skip_text)
    skipped = set(skipped_components or ())
    skipped.update(skip_selection.components)

    ordered_names = list(requested_components or manifest.default_components)
    components: list[ComponentSpec] = []
    for name in ordered_names:
        if name not in manifest.components:
            raise ValueError(f"Unknown component: {name}")
        if name in skipped:
            continue
        component = manifest.components[name]
        if component.distros and dist not in component.distros:
            raise ValueError(f"Component {name} is not enabled for dist {dist}")
        components.append(component)

    return BuildPlan(
        dist=dist,
        components=tuple(components),
        skipped_components=tuple(sorted(skipped)),
        publish_enabled=publish and not skip_selection.publish,
        skip_text=skip_text or "",
    )
