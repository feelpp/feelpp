from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest

from feelpp.ops.ci.workflow_plan import compute_workflow_plan, main


def _load_config() -> dict[str, object]:
    return json.loads(
        Path(__file__).resolve().parents[2].joinpath(".github", "plan-ci.json").read_text(encoding="utf-8")
    )


class WorkflowPlanTests(unittest.TestCase):
    def setUp(self) -> None:
        self.config = _load_config()

    def test_homebrew_runs_only_the_native_core(self) -> None:
        """The shared planner must recognize the target without creating an image."""
        target = "macos:homebrew"
        profiles = self.config["profiles"]
        for cfg in (self.config, profiles["ci"]):
            self.assertIn(target, cfg["targets"])
            self.assertNotIn(target, cfg["defaults"]["targets"])
            self.assertNotIn(target, cfg["fullBuild"]["targets"])
        self.assertNotIn(target, profiles["images"]["catalog"])
        self.assertNotIn(target, profiles["packaging"]["catalog"])

        outputs = compute_workflow_plan(
            config=self.config, mode="components", targets=[target], enabled_jobs=["feelpp"]
        )
        self.assertEqual(outputs["run_homebrew_core"], "true")
        for job in ("feelpp", "testsuite", "quickstart", "toolboxes", "mor", "full"):
            self.assertEqual(outputs[f"run_{job}"], "false")
            matrix = "component" if job == "feelpp" else job
            self.assertEqual(json.loads(outputs[f"{matrix}_matrix_json"]), {"include": []})
        self.assertEqual(json.loads(outputs["warnings_json"]), [])

    def test_homebrew_respects_job_filters_and_full_mode(self) -> None:
        """A skipped core or an unsupported selection must never start another build."""
        for mode, jobs in (
            ("components", []),
            ("components", ["quickstart", "testsuite", "toolboxes", "mor"]),
            ("full", ["feelpp-full"]),
            ("full", ["feelpp"]),
        ):
            with self.subTest(mode=mode, jobs=jobs):
                outputs = compute_workflow_plan(
                    config=self.config, mode=mode, targets=["macos:homebrew"], enabled_jobs=jobs
                )
                self.assertEqual(outputs["run_homebrew_core"], "false")
                self.assertEqual(outputs["run_feelpp"], "false")
                self.assertEqual(outputs["run_full"], "false")
                self.assertIn("supports only the feelpp component", outputs["warnings_json"])

    def test_homebrew_preserves_linux_jobs_in_a_mixed_request(self) -> None:
        """Adding the native target must leave all Linux matrices and job flags intact."""
        options = dict(config=self.config, mode="components", enabled_jobs=["feelpp", "quickstart"])
        targets = ["ubuntu:noble", "spack:openmpi"]
        linux = compute_workflow_plan(targets=targets, **options)
        mixed = compute_workflow_plan(targets=[*targets, "macos:homebrew"], **options)
        self.assertEqual(linux["run_homebrew_core"], "false")
        self.assertEqual(mixed["run_homebrew_core"], "true")
        for key in linux.keys() - {"requested_targets_json", "run_homebrew_core"}:
            self.assertEqual(mixed[key], linux[key], key)

    def test_components_mode_reroutes_spack_to_full(self) -> None:
        outputs = compute_workflow_plan(
            config=self.config,
            mode="components",
            targets=["debian:trixie", "spack:openmpi"],
            enabled_jobs=["feelpp", "testsuite", "quickstart", "toolboxes", "mor"],
        )

        self.assertEqual(json.loads(outputs["component_targets_json"]), ["debian:trixie"])
        self.assertEqual(json.loads(outputs["full_targets_json"]), ["spack:openmpi"])
        self.assertEqual(outputs["run_feelpp"], "true")
        self.assertEqual(outputs["run_testsuite"], "true")
        self.assertEqual(outputs["run_quickstart"], "true")
        self.assertEqual(outputs["run_toolboxes"], "true")
        self.assertEqual(outputs["run_mor"], "true")
        self.assertEqual(outputs["run_full"], "true")

    def test_existing_ci_catalog_key_still_resolves_linux_rows(self) -> None:
        """Older plans using matrixCatalogProfile must keep their image metadata."""
        ci = self.config["profiles"]["ci"]
        ci["matrixCatalogProfile"] = ci.pop("imageCatalogProfile")
        outputs = compute_workflow_plan(
            config=self.config, mode="components", targets=["ubuntu:noble"], enabled_jobs=["feelpp"]
        )
        self.assertEqual(outputs["run_homebrew_core"], "false")
        rows = json.loads(outputs["component_matrix_json"])["include"]
        self.assertEqual([row["oci_dist"] for row in rows], ["ubuntu-24.04"])

    def test_full_mode_uses_full_capable_targets_only(self) -> None:
        outputs = compute_workflow_plan(
            config=self.config,
            mode="full",
            targets=["ubuntu:noble", "spack:openmpi", "debian:trixie"],
            enabled_jobs=["feelpp-full"],
        )

        self.assertEqual(json.loads(outputs["component_targets_json"]), [])
        self.assertEqual(json.loads(outputs["full_targets_json"]), ["spack:openmpi"])
        self.assertEqual(outputs["run_feelpp"], "false")
        self.assertEqual(outputs["run_quickstart"], "false")
        self.assertEqual(outputs["run_toolboxes"], "false")
        self.assertEqual(outputs["run_full"], "true")
        matrix = json.loads(outputs["full_matrix_json"])
        self.assertEqual(matrix["include"][0]["spack_environment"], "cpu/openmpi")
        self.assertEqual(
            matrix["include"][0]["cmake_full_preset"],
            "release-clang-spack-cpu-openmpi",
        )
        warnings = json.loads(outputs["warnings_json"])
        self.assertEqual(len(warnings), 2)
        self.assertTrue(all("does not support full builds" in warning for warning in warnings))

    def test_default_images_include_openmpi5_with_current_apt_targets(self) -> None:
        images = self.config["profiles"]["images"]
        expected = [*images["groups"]["apt-current"], "spack:openmpi5"]
        self.assertEqual(images["defaults"]["targets"], expected)
        self.assertEqual(images["groups"]["env-current"], expected)

    def test_default_full_build_uses_openmpi5_catalog_row(self) -> None:
        full_build = self.config["profiles"]["ci"]["fullBuild"]
        self.assertEqual(self.config["fullBuild"], full_build)
        outputs = compute_workflow_plan(
            config=self.config,
            mode="full",
            targets=full_build["targets"],
            enabled_jobs=[full_build["job"]],
        )

        self.assertEqual(json.loads(outputs["full_targets_json"]), ["spack:openmpi5"])
        matrix = json.loads(outputs["full_matrix_json"])
        self.assertEqual(matrix["include"][0]["oci_dist"], "spack-openmpi5")
        self.assertEqual(matrix["include"][0]["spack_environment"], "cpu/openmpi5")
        self.assertEqual(
            matrix["include"][0]["cmake_full_preset"],
            "release-clang-spack-cpu-openmpi5",
        )
        self.assertEqual(outputs["run_full"], "true")
        self.assertEqual(json.loads(outputs["warnings_json"]), [])

    def test_openmpi5_components_only_run_with_opt_in(self) -> None:
        kwargs = {
            "config": self.config,
            "mode": "components",
            "targets": ["spack:openmpi5"],
            "enabled_jobs": ["feelpp"],
        }
        default_outputs = compute_workflow_plan(**kwargs)
        self.assertEqual(default_outputs["run_full"], "true")
        self.assertEqual(default_outputs["run_feelpp"], "false")

        opted_outputs = compute_workflow_plan(**kwargs, spack_components=True)
        self.assertEqual(json.loads(opted_outputs["component_targets_json"]), ["spack:openmpi5"])
        self.assertEqual(json.loads(opted_outputs["full_targets_json"]), [])
        self.assertEqual(opted_outputs["run_feelpp"], "true")
        self.assertEqual(opted_outputs["run_toolboxes"], "false")
        self.assertEqual(opted_outputs["run_mor"], "false")
        self.assertEqual(opted_outputs["run_full"], "false")

    def test_openmpi5_component_matrices_use_matching_presets(self) -> None:
        jobs = ["feelpp", "testsuite", "quickstart", "toolboxes", "mor"]
        outputs = compute_workflow_plan(
            config=self.config,
            mode="components",
            targets=["spack:openmpi5"],
            enabled_jobs=jobs,
            spack_components=True,
        )
        self.assertEqual(outputs["run_full"], "false")
        for job in jobs:
            with self.subTest(job=job):
                self.assertEqual(outputs[f"run_{job}"], "true")
                key = "component" if job == "feelpp" else job
                (row,) = json.loads(outputs[f"{key}_matrix_json"])["include"]
                self.assertEqual(row["target"], "spack:openmpi5")
                self.assertEqual(row[f"cmake_{job}_preset"], f"{job}-spack-openmpi5")

    def test_ci_profile_allows_spack_targets(self) -> None:
        ci_targets = self.config["profiles"]["ci"]["targets"]

        self.assertIn("spack:openmpi", ci_targets)
        self.assertIn("spack:openmpi5", ci_targets)
        self.assertIn("spack:mpich", ci_targets)

    def test_mpich_component_matrix_contains_only_core(self) -> None:
        outputs = compute_workflow_plan(
            config=self.config,
            mode="components",
            targets=["spack:mpich"],
            enabled_jobs=["feelpp", "testsuite", "quickstart", "toolboxes", "mor"],
            spack_components=True,
        )
        matrix = json.loads(outputs["component_matrix_json"])
        self.assertEqual([row["target"] for row in matrix["include"]], ["spack:mpich"])
        self.assertEqual(matrix["include"][0]["spack_environment"], "cpu/mpich")
        self.assertEqual(matrix["include"][0]["oci_dist"], "spack-mpich")
        self.assertEqual(outputs["run_feelpp"], "true")
        for job in ("testsuite", "quickstart", "toolboxes", "mor"):
            self.assertEqual(outputs[f"run_{job}"], "false")
            self.assertEqual(json.loads(outputs[f"{job}_matrix_json"])["include"], [])
        self.assertEqual(outputs["run_full"], "false")

    def test_mpich_does_not_enter_other_component_matrices_in_mixed_run(self) -> None:
        outputs = compute_workflow_plan(
            config=self.config,
            mode="components",
            targets=["ubuntu:noble", "spack:mpich"],
            enabled_jobs=["feelpp", "toolboxes"],
            spack_components=True,
        )
        self.assertEqual(
            [row["target"] for row in json.loads(outputs["component_matrix_json"])["include"]],
            ["ubuntu:noble", "spack:mpich"],
        )
        self.assertEqual(
            [row["target"] for row in json.loads(outputs["toolboxes_matrix_json"])["include"]],
            ["ubuntu:noble"],
        )

    def test_only_toolboxes_runs_toolboxes_without_feelpp(self) -> None:
        outputs = compute_workflow_plan(
            config=self.config,
            mode="components",
            targets=["ubuntu:noble"],
            enabled_jobs=["toolboxes"],
        )

        self.assertEqual(outputs["run_feelpp"], "false")
        self.assertEqual(outputs["run_testsuite"], "false")
        self.assertEqual(outputs["run_quickstart"], "false")
        self.assertEqual(outputs["run_toolboxes"], "true")
        self.assertEqual(outputs["run_mor"], "false")
        self.assertEqual(outputs["run_full"], "false")

    def test_only_testsuite_runs_testsuite_without_feelpp(self) -> None:
        outputs = compute_workflow_plan(
            config=self.config,
            mode="components",
            targets=["ubuntu:noble"],
            enabled_jobs=["testsuite"],
        )

        self.assertEqual(outputs["run_feelpp"], "false")
        self.assertEqual(outputs["run_testsuite"], "true")
        self.assertEqual(outputs["run_quickstart"], "false")
        self.assertEqual(outputs["run_toolboxes"], "false")
        self.assertEqual(outputs["run_mor"], "false")
        self.assertEqual(outputs["run_full"], "false")

    def test_only_quickstart_runs_quickstart_without_testsuite(self) -> None:
        outputs = compute_workflow_plan(
            config=self.config,
            mode="components",
            targets=["ubuntu:noble"],
            enabled_jobs=["quickstart"],
        )

        self.assertEqual(outputs["run_feelpp"], "false")
        self.assertEqual(outputs["run_testsuite"], "false")
        self.assertEqual(outputs["run_quickstart"], "true")
        self.assertEqual(outputs["run_toolboxes"], "false")
        self.assertEqual(outputs["run_mor"], "false")
        self.assertEqual(outputs["run_full"], "false")

    def test_only_feelpp_quickstart_runs_without_testsuite(self) -> None:
        outputs = compute_workflow_plan(
            config=self.config,
            mode="components",
            targets=["ubuntu:noble"],
            enabled_jobs=["feelpp", "quickstart"],
        )

        self.assertEqual(outputs["run_feelpp"], "true")
        self.assertEqual(outputs["run_testsuite"], "false")
        self.assertEqual(outputs["run_quickstart"], "true")
        self.assertEqual(outputs["run_toolboxes"], "false")
        self.assertEqual(outputs["run_mor"], "false")
        self.assertEqual(outputs["run_full"], "false")

    def test_only_mor_runs_mor_without_toolboxes(self) -> None:
        outputs = compute_workflow_plan(
            config=self.config,
            mode="components",
            targets=["ubuntu:noble"],
            enabled_jobs=["mor"],
        )

        self.assertEqual(outputs["run_feelpp"], "false")
        self.assertEqual(outputs["run_quickstart"], "false")
        self.assertEqual(outputs["run_toolboxes"], "false")
        self.assertEqual(outputs["run_mor"], "true")

    def test_main_writes_outputs_to_github_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            output_path = f"{tmpdir}/github_output.txt"
            rc = main(
                [
                    "--config-path",
                    str(Path(__file__).resolve().parents[2].joinpath(".github", "plan-ci.json")),
                    "--mode",
                    "components",
                    "--targets-json",
                    '["debian:trixie","spack:openmpi"]',
                    "--enabled-jobs-json",
                    '["feelpp","testsuite","quickstart","toolboxes","mor"]',
                    "--github-output",
                    output_path,
                ]
            )

            self.assertEqual(rc, 0)
            contents = Path(output_path).read_text(encoding="utf-8")
            self.assertIn("component_matrix_json<<FEELPP_OUTPUT_", contents)
            self.assertIn('{"include": [{"target": "debian:trixie"', contents)
            self.assertIn('"target": "spack:openmpi"', contents)


if __name__ == "__main__":
    unittest.main()
