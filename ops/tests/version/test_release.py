# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

from __future__ import annotations

import json
import subprocess
import tempfile
import unittest
from unittest import mock

from feelpp.ops.version.models import GitHubContributor, SemanticVersion
from feelpp.ops.version.release import GENERATED_NOTES_UNAVAILABLE, ReleaseService

from ops.tests.version.support import VersionRepoMixin

_DOCKER = "feelpp.ops.version.release.subprocess.run"
_INDEX = "\n\n".join(
    f"Package: {name}\nVersion: 0.111.0~preview.13-2"
    for name in (
        "python3-feelpp",
        "python3-feelpp-toolboxes",
        "python3-feelpp-mor",
        "libfeelpp-dev",
    )
)


class ReleaseTests(VersionRepoMixin, unittest.TestCase):
    def test_release_can_use_a_previous_tag_outside_head_ancestry(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            repo_root = self.make_repo(tmpdir)
            service = ReleaseService(repo_root)
            service.repository.bump_upstream(SemanticVersion.parse("0.112.0"))
            git_outputs = {
                ("rev-parse", "HEAD"): "abc123\n",
                ("rev-parse", "--verify", "refs/tags/v0.111.0"): "def456\n",
            }

            with (
                mock.patch.object(service, "_current_branch", return_value="develop"),
                mock.patch.object(service, "_repo_slug", return_value="feelpp/feelpp"),
                mock.patch.object(service, "_git_capture", side_effect=lambda args: git_outputs[tuple(args)]),
                mock.patch.object(service, "_ensure_clean_worktree"),
                mock.patch.object(service, "_ensure_head_pushed"),
                mock.patch.object(service, "_ensure_tag_absent"),
                mock.patch.object(service, "_ensure_github_checks_green"),
                mock.patch.object(service, "_verified_packages", side_effect=tuple),
                mock.patch(_DOCKER, return_value=mock.Mock(returncode=0)),
                mock.patch.object(service, "_publication_notes", return_value=""),
                mock.patch.object(
                    service, "_generated_notes_preview", return_value="Notes"
                ) as notes,
                mock.patch("feelpp.ops.version.release.run_checked") as run_checked,
            ):
                plan = service.execute_release(
                    "0.112.0",
                    dry_run=True,
                    previous_tag="v0.111.0",
                )

            self.assertEqual(plan.previous_tag, "v0.111.0")
            self.assertFalse(plan.prerelease)
            notes.assert_called_once_with(
                repo_slug="feelpp/feelpp",
                tag="v0.112.0",
                head_sha="abc123",
                previous_tag="v0.111.0",
            )
            run_checked.assert_not_called()

    def test_release_dry_run_builds_plan_without_publishing(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            repo_root = self.make_repo(tmpdir)
            manifest_path = repo_root / "packaging" / "manifest" / "components.toml"
            manifest_path.write_text(
                manifest_path.read_text(encoding="utf-8")
                .replace('package_revision = "4"', 'package_revision = "2"')
                .replace('package_revision = "5"', 'package_revision = "2"'),
                encoding="utf-8",
            )
            service = ReleaseService(repo_root)

            git_outputs = {
                ("branch", "--show-current"): "main\n",
                ("rev-parse", "HEAD"): "abc123\n",
                ("status", "--short"): "",
                ("rev-parse", "--abbrev-ref", "--symbolic-full-name", "@{u}"): "origin/main\n",
                ("rev-parse", "origin/main"): "abc123\n",
                ("tag", "--list", "v0.111.0-preview.13"): "",
                ("tag", "--merged", "HEAD", "--list", "v*"): "v0.110.0\nv0.111.0-preview.11\n",
                ("remote", "get-url", "origin"): "https://github.com/feelpp/feelpp.git\n",
            }

            def fake_git_capture(args: list[str], *, check: bool = True) -> str:
                key = tuple(args)
                if key not in git_outputs:
                    raise AssertionError(f"Unexpected git command: {args}")
                return git_outputs[key]

            changes = "## What's Changed\n* Fix packaging"
            papers = "## Recent Publications using Feel++\n\n- [Paper](https://hal.science/hal-1)"
            with (
                mock.patch.object(service, "_git_capture", side_effect=fake_git_capture),
                mock.patch.object(service, "_ensure_github_checks_green") as gh_checks,
                mock.patch.object(service, "_fetch_package_index", return_value=_INDEX) as fetch,
                mock.patch(_DOCKER, return_value=mock.Mock(returncode=0)) as docker,
                mock.patch.object(service, "_generated_notes_preview", return_value=changes),
                mock.patch.object(service, "_publication_notes", return_value=papers),
            ):
                plan = service.execute_release("0.111.0-preview.13", dry_run=True)

            gh_checks.assert_called_once()
            self.assertEqual(fetch.call_count, 2)
            self.assertEqual(docker.call_count, 4)
            self.assertEqual(plan.tag, "v0.111.0-preview.13")
            self.assertIn("## Packaging", plan.package_notes)
            self.assertIn("| Ubuntu 24.04 | `noble`", plan.package_notes)
            self.assertIn("| Ubuntu 26.04 | `resolute`", plan.package_notes)
            self.assertIn(
                "sudo apt install python3-feelpp=0.111.0~preview.13-2", plan.package_notes
            )
            self.assertIn("sudo apt install libfeelpp-dev=0.111.0~preview.13-2", plan.package_notes)
            self.assertNotIn("python3-feelpp-mor", plan.package_notes.split("### resolute")[1])
            self.assertNotIn("Recipes", plan.package_notes)
            ref = "ghcr.io/feelpp/feelpp:noble-v0.111.0-preview.13"
            self.assertIn(f"docker pull {ref}", plan.package_notes)
            self.assertIn(f"apptainer pull feelpp-noble.sif oras://{ref}-sif", plan.package_notes)
            self.assertEqual(plan.generated_notes_preview, changes)
            self.assertEqual(plan.release_notes, f"{plan.package_notes}\n\n{changes}\n\n{papers}")

    def test_release_prepare_rejects_stale_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            repo_root = self.make_repo(tmpdir)
            (repo_root / "codemeta.json").write_text(
                json.dumps(
                    {
                        "@context": "https://w3id.org/codemeta/3.0",
                        "@type": "SoftwareSourceCode",
                        "name": "Feel++",
                        "version": "v0.111.0-preview.12",
                    },
                    indent=2,
                )
                + "\n",
                encoding="utf-8",
            )
            service = ReleaseService(repo_root)

            with mock.patch.object(
                service, "_git_capture", side_effect=AssertionError("unexpected git")
            ):
                synced = service.repository.sync_metadata()

            self.assertEqual(str(synced.canonical_upstream_version()), "0.111.0-preview.13")
            self.assertIn(
                '"version": "v0.111.0-preview.13"',
                (repo_root / "codemeta.json").read_text(encoding="utf-8"),
            )

    def test_release_can_include_published_spack_full_image(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            repo_root = self.make_repo(tmpdir)
            manifest_path = repo_root / "packaging" / "manifest" / "components.toml"
            manifest_path.write_text(
                manifest_path.read_text(encoding="utf-8")
                .replace('package_revision = "4"', 'package_revision = "2"')
                .replace('package_revision = "5"', 'package_revision = "2"'),
                encoding="utf-8",
            )
            service = ReleaseService(repo_root)
            git_outputs = {
                ("branch", "--show-current"): "develop\n",
                ("rev-parse", "HEAD"): "abc123\n",
                ("status", "--short"): "",
                ("rev-parse", "--abbrev-ref", "--symbolic-full-name", "@{u}"): "origin/develop\n",
                ("rev-parse", "origin/develop"): "abc123\n",
                ("tag", "--list", "v0.111.0-preview.13"): "",
                ("tag", "--merged", "HEAD", "--list", "v*"): "v0.110.0\n",
                ("remote", "get-url", "origin"): "https://github.com/feelpp/feelpp.git\n",
            }

            def fake_git_capture(args: list[str], *, check: bool = True) -> str:
                return git_outputs[tuple(args)]

            with (
                mock.patch.object(service, "_git_capture", side_effect=fake_git_capture),
                mock.patch.object(service, "_ensure_github_checks_green"),
                mock.patch.object(service, "_fetch_package_index", return_value=_INDEX),
                mock.patch(_DOCKER, return_value=mock.Mock(returncode=0)) as container_check,
                mock.patch.object(service, "_publication_notes", return_value=""),
                mock.patch.object(service, "_generated_notes_preview", return_value=""),
            ):
                plan = service.execute_release(
                    "0.111.0-preview.13", dry_run=True,
                    dists=("noble",), spack_targets=("openmpi5",),
                )
            self.assertNotIn("## Recipes", plan.package_notes)

            spack_ref = "ghcr.io/feelpp/feelpp:spack-openmpi5-full"
            self.assertIn(f"docker pull {spack_ref}", plan.package_notes)
            self.assertIn("This is a rolling image tag", plan.package_notes)
            self.assertEqual(
                [check.dist for check in plan.container_checks],
                ["noble", "noble", "spack:openmpi5"],
            )
            self.assertEqual(container_check.call_count, 3)
            self.assertEqual(plan.container_checks[-1].candidate_refs, (spack_ref,))

            with self.assertRaisesRegex(ValueError, "Unknown Spack full-image target"):
                service._spack_container_checks(("unknown",), branch="develop")

    def test_release_dry_run_can_scope_distros_and_note_omissions(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            repo_root = self.make_repo(tmpdir)
            manifest_path = repo_root / "packaging" / "manifest" / "components.toml"
            manifest_path.write_text(
                manifest_path.read_text(encoding="utf-8")
                .replace('package_revision = "4"', 'package_revision = "2"')
                .replace('package_revision = "5"', 'package_revision = "2"'),
                encoding="utf-8",
            )
            service = ReleaseService(repo_root)

            git_outputs = {
                ("branch", "--show-current"): "main\n",
                ("rev-parse", "HEAD"): "abc123\n",
                ("status", "--short"): "",
                ("rev-parse", "--abbrev-ref", "--symbolic-full-name", "@{u}"): "origin/main\n",
                ("rev-parse", "origin/main"): "abc123\n",
                ("tag", "--list", "v0.111.0-preview.13"): "",
                ("tag", "--merged", "HEAD", "--list", "v*"): "v0.110.0\nv0.111.0-preview.11\n",
                ("remote", "get-url", "origin"): "https://github.com/feelpp/feelpp.git\n",
            }

            def fake_git_capture(args: list[str], *, check: bool = True) -> str:
                key = tuple(args)
                if key not in git_outputs:
                    raise AssertionError(f"Unexpected git command: {args}")
                return git_outputs[key]

            with (
                mock.patch.object(service, "_git_capture", side_effect=fake_git_capture),
                mock.patch.object(service, "_ensure_github_checks_green") as gh_checks,
                mock.patch.object(service, "_fetch_package_index", return_value=_INDEX) as fetch,
                mock.patch(_DOCKER, side_effect=[mock.Mock(returncode=i) for i in (0, 1, 0)]),
                mock.patch.object(
                    service, "_generated_notes_preview", return_value=GENERATED_NOTES_UNAVAILABLE
                ),
                mock.patch.object(service, "_publication_notes", return_value=""),
            ):
                plan = service.execute_release(
                    "0.111.0-preview.13", dry_run=True, dists=("noble",)
                )

            gh_checks.assert_called_once()
            fetch.assert_called_once()
            self.assertEqual({check.dist for check in plan.package_checks}, {"noble"})
            self.assertEqual({check.dist for check in plan.container_checks}, {"noble"})
            self.assertIn("This release omits resolute.", plan.package_notes)
            self.assertNotIn("resolute-v", plan.package_notes)
            self.assertNotIn("/ubuntu/resolute", plan.package_notes)
            self.assertEqual(plan.release_notes, plan.package_notes)
            ref = "ghcr.io/feelpp/feelpp:noble-v0.111.0-preview.13"
            self.assertIn(f"oras://{ref}_sif", plan.package_notes)
            self.assertNotIn(f"{ref}-sif", plan.package_notes)
            self.assertEqual(plan.container_checks[1].verified_ref, f"{ref}_sif")

    def test_generated_notes_preview_uses_github_release_notes_api(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            repo_root = self.make_repo(tmpdir)
            service = ReleaseService(repo_root)
            with mock.patch(
                "feelpp.ops.version.release.run_capture",
                return_value=json.dumps({"body": "## What's Changed\n* closes #1"}),
            ) as run_capture_mock:
                preview = service._generated_notes_preview(
                    repo_slug="feelpp/feelpp",
                    tag="v0.111.0-preview.13",
                    head_sha="abc123",
                    previous_tag="v0.111.0-preview.12",
                )

        self.assertIn("## What's Changed", preview)
        self.assertEqual(
            run_capture_mock.call_args.args[0],
            [
                "gh",
                "api",
                "repos/feelpp/feelpp/releases/generate-notes",
                "-X",
                "POST",
                "-f",
                "tag_name=v0.111.0-preview.13",
                "-f",
                "target_commitish=abc123",
                "-f",
                "previous_tag_name=v0.111.0-preview.12",
            ],
        )

    def test_previous_tag_for_prerelease_uses_previous_prerelease_in_same_series(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            repo_root = self.make_repo(tmpdir)
            service = ReleaseService(repo_root)

            with mock.patch.object(
                service,
                "_git_capture",
                return_value="v0.110.0\nv0.111.0-preview.1\nv0.111.0-preview.11\n",
            ):
                previous = service._previous_tag("v0.111.0-preview.13")

        self.assertEqual(previous, "v0.111.0-preview.11")

    def test_previous_tag_for_stable_release_skips_prereleases(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            repo_root = self.make_repo(tmpdir)
            service = ReleaseService(repo_root)

            with mock.patch.object(
                service,
                "_git_capture",
                return_value="v0.110.0\nv0.111.0-preview.11\n",
            ):
                previous = service._previous_tag("v0.111.0")

        self.assertEqual(previous, "v0.110.0")

    def test_previous_tag_for_patch_release_uses_previous_stable(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            repo_root = self.make_repo(tmpdir)
            service = ReleaseService(repo_root)

            with mock.patch.object(
                service,
                "_git_capture",
                return_value="v0.110.0\nv0.111.0-preview.11\nv0.111.0\n",
            ):
                previous = service._previous_tag("v0.111.1")

        self.assertEqual(previous, "v0.111.0")

    def test_release_contributors_are_derived_from_generated_notes(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            repo_root = self.make_repo(tmpdir)
            service = ReleaseService(repo_root)
            plan = mock.Mock(
                generated_notes_preview=(
                    "## What's Changed\n"
                    "* Fix packaging by @prudhomm in https://github.com/feelpp/feelpp/pull/1\n"
                    "* Improve release notes by @Philand in https://github.com/feelpp/feelpp/pull/2\n"
                    "## New Contributors\n"
                    "* @Philand made their first contribution in https://github.com/feelpp/feelpp/pull/2\n"
                    "* @dependabot[bot] updated dependencies in https://github.com/feelpp/feelpp/pull/3\n"
                )
            )

            responses = [
                {"login": "prudhomm", "name": "Christophe Prud'homme", "type": "User"},
                {"login": "Philand", "name": "Philippe Pincon", "type": "User"},
                {"login": "dependabot[bot]", "name": "dependabot", "type": "Bot"},
            ]

            def fake_run_capture(args, *, cwd=None, check=True):
                return json.dumps(responses.pop(0))

            with mock.patch("feelpp.ops.version.release.run_capture", side_effect=fake_run_capture):
                contributors = service._release_contributors(plan)

            self.assertEqual(
                contributors,
                (
                    GitHubContributor(login="prudhomm", name="Christophe Prud'homme"),
                    GitHubContributor(login="Philand", name="Philippe Pincon"),
                ),
            )

    def test_release_contributors_are_empty_when_notes_are_unavailable(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            repo_root = self.make_repo(tmpdir)
            service = ReleaseService(repo_root)
            plan = mock.Mock(generated_notes_preview=GENERATED_NOTES_UNAVAILABLE)

            contributors = service._release_contributors(plan)

            self.assertEqual(contributors, ())

    def test_release_keeps_credits_when_notes_have_no_new_people(self) -> None:
        """A missing profile followed by a resolved creator must never add a login."""
        with tempfile.TemporaryDirectory() as tmpdir:
            root = self.make_repo(tmpdir)
            service = ReleaseService(root)
            files = [root / ".zenodo.json", root / "codemeta.json", root / "CITATION.cff"]
            original = [path.read_bytes() for path in files]
            note = "Fix by @prudhomm"

            for notes, response in (
                (GENERATED_NOTES_UNAVAILABLE, None),
                (note, subprocess.CalledProcessError(1, ["gh", "api"])),
                (note, "invalid JSON"),
                (note, '{"login": "prudhomm", "name": null}'),
                (note, '{"login": "prudhomm", "name": "  "}'),
                (note, json.dumps({"login": "prudhomm", "name": "Christophe Prud'homme"})),
            ):
                plan = mock.Mock(
                    requested_version="0.111.0-preview.13", generated_notes_preview=notes
                )
                with (
                    self.subTest(response=response),
                    mock.patch("feelpp.ops.version.release.run_capture", side_effect=[response]),
                    mock.patch.object(service, "_git_capture", return_value=""),
                ):
                    service._sync_release_metadata(plan, require_unchanged=True)
                    self.assertEqual([path.read_bytes() for path in files], original)

    def test_release_keeps_login_credits_and_distinct_unicode_names(self) -> None:
        """A resolved login stays credited once and Unicode names survive repeat syncs."""
        with tempfile.TemporaryDirectory() as tmpdir:
            root = self.make_repo(tmpdir)
            service = ReleaseService(root)
            service.repository.sync_metadata(contributors=(GitHubContributor(login="legacy"),))
            plan = mock.Mock(
                requested_version="0.111.0-preview.13",
                generated_notes_preview="Fix by @Legacy, @first, @second, @third and @unknown",
            )
            people = (
                GitHubContributor(login="Legacy", name="Existing Person"),
                GitHubContributor(login="first", name="张伟"),
                GitHubContributor(login="second", name="李伟"),
                GitHubContributor(login="third", name="张 Wei"),
                GitHubContributor(login="unknown"),
            )
            with (
                mock.patch.object(service, "_github_contributor", side_effect=people * 2),
                mock.patch.object(service, "_git_capture", return_value=""),
            ):
                for _ in range(2):
                    service._sync_release_metadata(plan)

            zenodo = json.loads((root / ".zenodo.json").read_text(encoding="utf-8"))
            codemeta = json.loads((root / "codemeta.json").read_text(encoding="utf-8"))
            self.assertEqual(
                [entry["name"] for entry in zenodo["contributors"]],
                ["legacy", "张伟", "李伟", "Wei, 张"],
            )
            self.assertEqual(
                codemeta["contributor"],
                [
                    {"@type": "Person", "name": "legacy"},
                    {"@type": "Person", "name": "张伟"},
                    {"@type": "Person", "name": "李伟"},
                    {"@type": "Person", "givenName": "张", "familyName": "Wei"},
                ],
            )

    def test_release_appends_new_people_once_and_preserves_credit_details(self) -> None:
        """Partial notes keep prior affiliations and order across repeated syncs."""
        with tempfile.TemporaryDirectory() as tmpdir:
            root = self.make_repo(tmpdir)
            service = ReleaseService(root)
            plan = mock.Mock(
                requested_version="0.111.0-preview.13", generated_notes_preview="Fix by @Philand"
            )
            person = GitHubContributor(login="Philand", name="Philippe Pincon")
            with (
                mock.patch.object(service, "_github_contributor", return_value=person),
                mock.patch.object(service, "_git_capture", return_value=""),
            ):
                for _ in range(2):
                    service._sync_release_metadata(plan)

            zenodo = json.loads((root / ".zenodo.json").read_text(encoding="utf-8"))
            self.assertEqual(
                zenodo["contributors"],
                [
                    {"name": "Saigre, Thomas", "affiliation": "IRMA", "type": "Researcher"},
                    {"name": "Pincon, Philippe", "type": "Researcher"},
                ],
            )
            codemeta = json.loads((root / "codemeta.json").read_text(encoding="utf-8"))
            self.assertEqual(
                codemeta["contributor"],
                [
                    {"@type": "Person", "givenName": "Thomas", "familyName": "Saigre"},
                    {"@type": "Person", "givenName": "Philippe", "familyName": "Pincon"},
                ],
            )

    def test_execute_release_commits_metadata_before_tag(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            repo_root = self.make_repo(tmpdir)
            manifest_path = repo_root / "packaging" / "manifest" / "components.toml"
            manifest_path.write_text(
                manifest_path.read_text(encoding="utf-8")
                .replace('package_revision = "4"', 'package_revision = "2"')
                .replace('package_revision = "5"', 'package_revision = "2"'),
                encoding="utf-8",
            )
            (repo_root / "codemeta.json").write_text(
                (repo_root / "codemeta.json").read_text(encoding="utf-8").replace("v0.111.0-preview.13", "v0.111.0-preview.12"),
                encoding="utf-8",
            )
            service = ReleaseService(repo_root)

            git_outputs = {
                ("branch", "--show-current"): "main\n",
                ("rev-parse", "HEAD"): "def456\n",
                ("status", "--short"): "",
                ("rev-parse", "--abbrev-ref", "--symbolic-full-name", "@{u}"): "origin/main\n",
                ("rev-parse", "origin/main"): "def456\n",
                ("tag", "--list", "v0.111.0-preview.13"): "",
                ("tag", "--merged", "HEAD", "--list", "v*"): "v0.110.0\nv0.111.0-preview.11\n",
                ("remote", "get-url", "origin"): "https://github.com/feelpp/feelpp.git\n",
                ("status", "--short", "--", "codemeta.json", ".zenodo.json", "CITATION.cff"): " M codemeta.json\n",
            }
            head_calls = {"count": 0}

            def fake_git_capture(args: list[str], *, check: bool = True) -> str:
                key = tuple(args)
                if key == ("rev-parse", "HEAD"):
                    head_calls["count"] += 1
                    return "def456\n" if head_calls["count"] <= 2 else "fedcba\n"
                if key not in git_outputs:
                    raise AssertionError(f"Unexpected git command: {args}")
                return git_outputs[key]

            checked_commands: list[list[str]] = []

            def fake_run_checked(args, *, cwd=None, **kwargs) -> None:
                checked_commands.append([str(arg) for arg in args])

            with (
                mock.patch.object(service, "_git_capture", side_effect=fake_git_capture),
                mock.patch.object(service, "_ensure_github_checks_green"),
                mock.patch.object(service, "_fetch_package_index", return_value=_INDEX),
                mock.patch(_DOCKER, return_value=mock.Mock(returncode=0)),
                mock.patch.object(
                    service, "_generated_notes_preview", return_value="## What's Changed\n* Fix"
                ),
                mock.patch.object(service, "_publication_notes", return_value=""),
                mock.patch.object(
                    service,
                    "_release_contributors",
                    return_value=(GitHubContributor(login="Philand", name="Philippe Pincon"),),
                ),
                mock.patch("feelpp.ops.version.release.run_checked", side_effect=fake_run_checked),
            ):
                plan = service.execute_release("0.111.0-preview.13", dry_run=False)

            self.assertEqual(plan.head_sha, "fedcba")
            self.assertIn(["git", "add", "--", "codemeta.json", ".zenodo.json", "CITATION.cff"], checked_commands)
            self.assertIn(
                ["git", "commit", "-m", "chore(release): sync metadata for v0.111.0-preview.13 [ci skip]"],
                checked_commands,
            )
            self.assertIn(["git", "push", "origin", "main"], checked_commands)
            self.assertIn(["git", "tag", "-a", "v0.111.0-preview.13", "-m", "v0.111.0-preview.13", "fedcba"], checked_commands)
            self.assertIn('"version": "v0.111.0-preview.13"', (repo_root / "codemeta.json").read_text(encoding="utf-8"))
            self.assertIn('"familyName": "Pincon"', (repo_root / "codemeta.json").read_text(encoding="utf-8"))
            self.assertIn('"name": "Pincon, Philippe"', (repo_root / ".zenodo.json").read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
