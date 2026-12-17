# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

from __future__ import annotations

import json
import os
import tempfile
import unicodedata
from collections.abc import Callable
from contextlib import ExitStack
from dataclasses import replace
from datetime import datetime
from pathlib import Path
from typing import TypeVar

from feelpp.pkg.config import detect_flavor, discover_repo_root
from feelpp.pkg.graph import ComponentSpec, load_manifest
from feelpp.pkg.shell import run_capture

from .homebrew import FORMULA_PATH, update_formula
from .models import (
    CMakeVersionRecord,
    DebianPackageRecord,
    DebianPackageVersion,
    GitHubContributor,
    MaintainerIdentity,
    MetadataVersionRecord,
    RepoVersionState,
    SemanticVersion,
)
from .targets import (
    CitationCffVersionTarget,
    CMakeVersionTarget,
    DebianChangelogTarget,
    JsonMetadataVersionTarget,
)

CMAKE_TARGET_PATHS = (
    ("feelpp", Path("feelpp.version.cmake")),
)

Record = TypeVar("Record", CMakeVersionRecord, MetadataVersionRecord, DebianPackageRecord)


def current_timestamp() -> datetime:
    return datetime.now().astimezone()


def resolve_maintainer_identity(repo_root: Path) -> MaintainerIdentity:
    name = os.getenv("DEBFULLNAME") or _git_config(repo_root, "user.name") or "Feel++ Release Automation"
    email = (
        os.getenv("DEBEMAIL")
        or os.getenv("EMAIL")
        or _git_config(repo_root, "user.email")
        or "noreply@feelpp.org"
    )
    return MaintainerIdentity(name=name, email=email)


def _git_config(repo_root: Path, key: str) -> str | None:
    try:
        value = run_capture(["git", "config", "--get", key], cwd=repo_root, check=False).strip()
    except FileNotFoundError:
        return None
    return value or None


def _normalize_person_name(raw: str) -> str:
    """Match both name orders while keeping letters and marks across scripts."""
    characters = []
    for char in unicodedata.normalize("NFKC", raw.casefold()):
        # Keep the existing accent-insensitive matching for Latin names.
        if unicodedata.name(char, "").startswith("LATIN "):
            char = unicodedata.normalize("NFD", char)[0]
        if char.isalnum() or unicodedata.category(char).startswith("M"):
            characters.append(char)
        else:
            characters.append(" ")
    return " ".join(sorted("".join(characters).split()))


def _person_name_from_object(payload: object) -> str | None:
    if not isinstance(payload, dict):
        return None
    name = str(payload.get("name") or "").strip()
    if name:
        return name
    given = str(payload.get("givenName") or "").strip()
    family = str(payload.get("familyName") or "").strip()
    combined = " ".join(part for part in (given, family) if part).strip()
    return combined or None


def _format_zenodo_person_name(raw: str) -> str:
    cleaned = " ".join(raw.split())
    if "," in cleaned:
        return cleaned
    parts = cleaned.split()
    if len(parts) < 2:
        return cleaned
    return f"{parts[-1]}, {' '.join(parts[:-1])}"


def _zenodo_person_entry(contributor: GitHubContributor) -> dict[str, object]:
    return {"name": _format_zenodo_person_name(contributor.display_name), "type": "Researcher"}


def _codemeta_person_entry(contributor: GitHubContributor) -> dict[str, object]:
    display_name = " ".join(contributor.display_name.split())
    parts = display_name.split()
    entry: dict[str, object] = {"@type": "Person"}
    if len(parts) >= 2:
        entry["givenName"] = " ".join(parts[:-1])
        entry["familyName"] = parts[-1]
    else:
        entry["name"] = display_name
    return entry


def _checkout_state(state: RepoVersionState, root: Path) -> RepoVersionState:
    """Report checkout paths for records read from the private version files."""

    def relocate(records: tuple[Record, ...]) -> tuple[Record, ...]:
        return tuple(
            replace(record, path=root / record.path.relative_to(state.repo_root))
            for record in records
        )

    return replace(
        state,
        repo_root=root,
        cmake_versions=relocate(state.cmake_versions),
        metadata_versions=relocate(state.metadata_versions),
        package_versions=relocate(state.package_versions),
        changelog_versions=relocate(state.changelog_versions),
    )


def _replace_version_file(path: Path, expected: bytes, content: bytes) -> None:
    """Replace one file on its own filesystem after a final check for edits."""
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        replacement = Path(tmp) / path.name
        replacement.write_bytes(content)
        replacement.chmod(path.stat().st_mode & 0o777)
        if path.read_bytes() != expected:
            raise RuntimeError(f"File changed during version update: {path}")
        replacement.replace(path)


def _apply_version_files(originals: dict[Path, bytes], copies: dict[Path, Path]) -> None:
    """Check all inputs before writing and undo only our own changes on failure."""
    updates = {path: copy.read_bytes() for path, copy in copies.items()}
    for path, original in originals.items():
        if path.read_bytes() != original:
            raise RuntimeError(f"File changed during export: {path}")

    def restore(path: Path) -> None:
        if path.is_file() and path.read_bytes() == updates[path]:
            _replace_version_file(path, updates[path], originals[path])

    with ExitStack() as rollback:
        for path, content in updates.items():
            if content != originals[path]:
                _replace_version_file(path, originals[path], content)
                rollback.callback(restore, path)
        rollback.pop_all()


class VersionRepository:
    def __init__(self, repo_root: str | Path | None = None) -> None:
        self.repo_root = Path(repo_root).expanduser().resolve() if repo_root else discover_repo_root()

    @property
    def manifest_path(self) -> Path:
        return self.repo_root / "packaging" / "manifest" / "components.toml"

    def cmake_targets(self) -> tuple[CMakeVersionTarget, ...]:
        return tuple(
            CMakeVersionTarget(name=name, path=self.repo_root / relative_path)
            for name, relative_path in CMAKE_TARGET_PATHS
        )

    def changelog_targets(self) -> tuple[DebianChangelogTarget, ...]:
        base = self.repo_root / "packaging" / "debian"
        targets: list[DebianChangelogTarget] = []
        for path in sorted(base.glob("*/*/debian/changelog")):
            component = path.parts[-4]
            dist = path.parts[-3]
            targets.append(DebianChangelogTarget(component=component, dist=dist, path=path))
        return tuple(targets)

    def metadata_targets(self) -> tuple[JsonMetadataVersionTarget | CitationCffVersionTarget, ...]:
        candidates = (
            JsonMetadataVersionTarget(name="codemeta", path=self.repo_root / "codemeta.json"),
            JsonMetadataVersionTarget(name="zenodo", path=self.repo_root / ".zenodo.json"),
            CitationCffVersionTarget(name="citation", path=self.repo_root / "CITATION.cff"),
        )
        return tuple(target for target in candidates if target.path.exists())

    def metadata_paths(self) -> tuple[Path, ...]:
        return tuple(target.path for target in self.metadata_targets())

    def manifest(self):
        return load_manifest(self.manifest_path)

    def package_versions(self, version: SemanticVersion) -> tuple[DebianPackageRecord, ...]:
        manifest = self.manifest()
        records: list[DebianPackageRecord] = []
        for component_name in sorted(manifest.components):
            component = manifest.components[component_name]
            for dist in component.distros:
                records.append(
                    DebianPackageRecord(
                        component=component.name,
                        dist=dist,
                        flavor=detect_flavor(dist),
                        source_name=component.name,
                        path=self.manifest_path,
                        version=DebianPackageVersion.parse(component.package_version(version.debian_upstream, dist)),
                        origin="manifest",
                    )
                )
        return tuple(records)

    def _mutable_paths(self) -> tuple[Path, ...]:
        unique: dict[Path, None] = {}
        for target in self.cmake_targets():
            unique[target.path] = None
        for target in self.metadata_targets():
            unique[target.path] = None
        unique[self.manifest_path] = None
        for target in self.changelog_targets():
            unique[target.path] = None
        return tuple(unique.keys())

    def _run_update(
        self,
        operation: Callable[[VersionRepository], RepoVersionState],
        *,
        dry_run: bool,
        tap: Path | None = None,
    ) -> RepoVersionState:
        """Isolate previews and Homebrew exports from both live checkouts."""
        if not dry_run and tap is None:
            return operation(self)

        paths = self._mutable_paths()
        try:
            with tempfile.TemporaryDirectory(prefix="feelpp-version-") as tmp:
                private = VersionRepository(Path(tmp) / "source")
                copies = {p: private.repo_root / p.relative_to(self.repo_root) for p in paths}
                private_tap = Path(tmp) / "tap"
                if tap is not None:
                    copies[tap / FORMULA_PATH] = private_tap / FORMULA_PATH
                originals = {path: path.read_bytes() for path in copies}
                for path, copy in copies.items():
                    copy.parent.mkdir(parents=True, exist_ok=True)
                    copy.write_bytes(originals[path])

                state = _checkout_state(operation(private), self.repo_root)
                if tap is not None:
                    source = update_formula(
                        self.repo_root,
                        private_tap,
                        state.canonical_upstream_version(),
                        paths,
                        work_tree=private.repo_root,
                        dry_run=dry_run,
                    )
                    source["formula"] = str(tap / FORMULA_PATH)
                    state = replace(state, homebrew=source)
                if not dry_run:
                    if self._mutable_paths() != paths:
                        raise RuntimeError("Version file list changed during export")
                    _apply_version_files(originals, copies)
                return state
        except OSError as exc:
            raise RuntimeError(f"Cannot prepare version files: {exc}") from exc

    def _component_section_headers(self, component: str) -> tuple[str, ...]:
        return (
            f"[components.{component}]",
            f'[components."{component}"]',
        )

    def _render_manifest_value(self, value: str | dict[str, str]) -> str:
        if isinstance(value, dict):
            if not value:
                return "{}"
            rendered = ", ".join(
                f'{dist} = "{revision}"' for dist, revision in sorted(value.items())
            )
            return f"{{ {rendered} }}"
        return f'"{value}"'

    def _set_component_manifest_field(
        self,
        component: str,
        field: str,
        value: str | dict[str, str] | None,
    ) -> None:
        path = self.manifest_path
        lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
        headers = self._component_section_headers(component)

        start_index: int | None = None
        for index, raw_line in enumerate(lines):
            if raw_line.strip() in headers:
                start_index = index
                break
        if start_index is None:
            raise KeyError(f"Component {component} not found in {path}")

        end_index = len(lines)
        for index in range(start_index + 1, len(lines)):
            stripped = lines[index].strip()
            if stripped.startswith("[components.") or (
                stripped.startswith("[") and not stripped.startswith("[components.")
            ):
                end_index = index
                break

        for index in range(start_index + 1, end_index):
            if lines[index].lstrip().startswith(f"{field} ="):
                if value is None:
                    del lines[index]
                else:
                    lines[index] = f"{field} = {self._render_manifest_value(value)}\n"
                path.write_text("".join(lines), encoding="utf-8")
                return

        if value is None:
            return

        insert_at = end_index
        while insert_at > start_index + 1 and lines[insert_at - 1].strip() == "":
            insert_at -= 1
        lines.insert(insert_at, f"{field} = {self._render_manifest_value(value)}\n")
        path.write_text("".join(lines), encoding="utf-8")

    def _set_component_package_revision(self, component: str, revision: str) -> None:
        self._set_component_manifest_field(component, "package_revision", revision)

    def _set_component_package_revision_by_dist(
        self,
        component: str,
        revisions: dict[str, str] | None,
    ) -> None:
        self._set_component_manifest_field(
            component,
            "package_revision_by_dist",
            revisions or None,
        )

    def _selected_changelog_targets(
        self,
        dists: tuple[str, ...] | None = None,
    ) -> tuple[DebianChangelogTarget, ...]:
        if not dists:
            return self.changelog_targets()
        selected = set(dists)
        return tuple(target for target in self.changelog_targets() if target.dist in selected)

    def _normalize_component_revisions(
        self,
        component: ComponentSpec,
        per_dist_revisions: dict[str, str],
    ) -> tuple[str, dict[str, str]]:
        current_default = str(component.package_revision)
        enabled_dists = [dist for dist in component.distros if dist in per_dist_revisions]
        if not enabled_dists:
            return current_default, {}

        distinct = {per_dist_revisions[dist] for dist in enabled_dists}
        if len(distinct) == 1:
            return next(iter(distinct)), {}

        counts: dict[str, int] = {}
        for dist in enabled_dists:
            revision = per_dist_revisions[dist]
            counts[revision] = counts.get(revision, 0) + 1
        max_count = max(counts.values())
        candidates = {revision for revision, count in counts.items() if count == max_count}
        default_revision = current_default if current_default in candidates else sorted(candidates)[0]
        overrides = {
            dist: revision
            for dist, revision in per_dist_revisions.items()
            if revision != default_revision
        }
        return default_revision, overrides

    def _apply_component_dist_revision_bump(
        self,
        component: ComponentSpec,
        *,
        upstream: SemanticVersion,
        dists: tuple[str, ...] | None = None,
    ) -> None:
        selected_dists = set(dists or component.distros)
        selected_dists &= set(component.distros)
        if not selected_dists:
            return

        per_dist_revisions = {
            dist: component.revision_for_dist(dist)
            for dist in component.distros
        }
        for dist in selected_dists:
            current = DebianPackageVersion.parse(component.package_version(upstream.debian_upstream, dist))
            per_dist_revisions[dist] = current.increment_revision().revision

        default_revision, overrides = self._normalize_component_revisions(component, per_dist_revisions)
        self._set_component_package_revision(component.name, default_revision)
        self._set_component_package_revision_by_dist(component.name, overrides)

    def _reset_component_package_revisions(self, component: str) -> None:
        self._set_component_package_revision(component, "1")
        self._set_component_package_revision_by_dist(component, None)

    def sync_changelogs(
        self,
        *,
        message: str = "Packaging metadata sync",
        identity: MaintainerIdentity | None = None,
        timestamp: datetime | None = None,
        dists: tuple[str, ...] | None = None,
        dry_run: bool = False,
    ) -> RepoVersionState:
        def apply(repo: VersionRepository) -> RepoVersionState:
            state = repo.read_state()
            canonical = state.canonical_upstream_version()
            manifest = repo.manifest()
            resolved_identity = identity or resolve_maintainer_identity(self.repo_root)
            resolved_timestamp = timestamp or current_timestamp()

            for target in repo._selected_changelog_targets(dists):
                component = manifest.components[target.component]
                target.prepend_entry(
                    DebianPackageVersion.parse(component.package_version(canonical.debian_upstream, target.dist)),
                    message=message,
                    identity=resolved_identity,
                    timestamp=resolved_timestamp,
                )
            return repo.read_state()

        return self._run_update(apply, dry_run=dry_run)

    def read_state(self) -> RepoVersionState:
        cmake_versions = tuple(target.read() for target in self.cmake_targets())
        canonical = cmake_versions[0].version
        return RepoVersionState(
            repo_root=self.repo_root,
            cmake_versions=cmake_versions,
            package_versions=self.package_versions(canonical),
            metadata_versions=tuple(target.read() for target in self.metadata_targets()),
            changelog_versions=tuple(target.read() for target in self.changelog_targets()),
        )

    def _sync_release_contributors(
        self, contributors: tuple[GitHubContributor, ...], *, merge: bool
    ) -> None:
        for filename, authors, credits, render in (
            (".zenodo.json", "creators", "contributors", _zenodo_person_entry),
            ("codemeta.json", "author", "contributor", _codemeta_person_entry),
        ):
            path = self.repo_root / filename
            if not path.exists():
                continue
            payload = json.loads(path.read_text(encoding="utf-8"))
            previous = payload.get(credits, [])
            existing = {
                name.casefold(): entry
                for entry in previous
                if (name := _person_name_from_object(entry))
            }
            author_names = {
                name.casefold()
                for entry in payload.get(authors, [])
                if (name := _person_name_from_object(entry))
            }
            # Compare legacy login credits literally, keeping hyphens significant.
            listed_names = author_names | existing.keys()
            by_name = {_normalize_person_name(name): entry for name, entry in existing.items()}
            seen = {_normalize_person_name(name) for name in author_names}
            updated = previous.copy() if merge else []
            if merge:
                seen.update(by_name)

            for contributor in contributors:
                if merge and (
                    not (contributor.name or "").strip()
                    or contributor.login.casefold() in listed_names
                ):
                    continue
                name = _normalize_person_name(contributor.display_name)
                if not name or name in seen:
                    continue
                seen.add(name)
                updated.append(by_name[name] if name in by_name else render(contributor))

            if merge and updated == previous:
                continue
            payload[credits] = updated
            text = json.dumps(payload, indent=2, ensure_ascii=False)
            path.write_text(text + "\n", encoding="utf-8")

    def sync_metadata(
        self,
        *,
        version: SemanticVersion | None = None,
        contributors: tuple[GitHubContributor, ...] | None = None,
        merge_contributors: bool = False,
        dry_run: bool = False,
    ) -> RepoVersionState:
        """Synchronize citation versions and optional contributor lists.

        Parameters
        ----------
        version
            Target version. Defaults to the current upstream version.
        contributors
            Omit to keep existing credits. An explicit tuple replaces the lists
            by default, including clearing them with an empty tuple.
        merge_contributors
            Append new named contributors from partial release notes. Skip
            unresolved profiles and people already credited by name or login.
        dry_run
            Perform the same updates on private copies.

        Returns
        -------
        RepoVersionState
            Version state after updating or previewing the citation files.
        """

        def apply(repo: VersionRepository) -> RepoVersionState:
            state = repo.read_state()
            target_version = version or state.canonical_upstream_version()
            for target in repo.metadata_targets():
                target.write(target_version)
            if contributors is not None:
                repo._sync_release_contributors(contributors, merge=merge_contributors)
            return repo.read_state()

        return self._run_update(apply, dry_run=dry_run)

    def bump_upstream(
        self,
        version: SemanticVersion,
        *,
        tap: Path | None = None,
        message: str = "New upstream release",
        identity: MaintainerIdentity | None = None,
        timestamp: datetime | None = None,
        dry_run: bool = False,
    ) -> RepoVersionState:
        def apply(repo: VersionRepository) -> RepoVersionState:
            resolved_identity = identity or resolve_maintainer_identity(self.repo_root)
            resolved_timestamp = timestamp or current_timestamp()
            manifest = repo.manifest()

            for target in repo.cmake_targets():
                target.write(version)

            for target in repo.metadata_targets():
                target.write(version)

            for component_name in manifest.components:
                repo._reset_component_package_revisions(component_name)

            refreshed_manifest = repo.manifest()

            for target in repo.changelog_targets():
                target.prepend_entry(
                    DebianPackageVersion.parse(
                        refreshed_manifest.components[target.component].package_version(
                            version.debian_upstream,
                            target.dist,
                        )
                    ),
                    message=message,
                    identity=resolved_identity,
                    timestamp=resolved_timestamp,
                )
            return repo.read_state()

        return self._run_update(apply, dry_run=dry_run, tap=tap)

    def bump_revision(
        self,
        *,
        message: str = "Packaging revision update",
        identity: MaintainerIdentity | None = None,
        timestamp: datetime | None = None,
        dists: tuple[str, ...] | None = None,
        dry_run: bool = False,
    ) -> RepoVersionState:
        def apply(repo: VersionRepository) -> RepoVersionState:
            state = repo.read_state()
            canonical = state.canonical_upstream_version()
            state.require_matching_package_upstreams(expected=canonical)
            manifest = repo.manifest()

            resolved_identity = identity or resolve_maintainer_identity(self.repo_root)
            resolved_timestamp = timestamp or current_timestamp()

            for component in manifest.components.values():
                repo._apply_component_dist_revision_bump(
                    component,
                    upstream=canonical,
                    dists=dists,
                )

            return repo.sync_changelogs(
                message=message,
                identity=resolved_identity,
                timestamp=resolved_timestamp,
                dists=dists,
            )

        return self._run_update(apply, dry_run=dry_run)
