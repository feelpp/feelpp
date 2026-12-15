# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Check the dedicated Homebrew workflow and its interaction with Linux CI."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess

import pytest
import yaml


WORKFLOW = Path(__file__).resolve().parents[2] / ".github/workflows/ci-homebrew.yml"


def test_homebrew_workflow_changes_do_not_trigger_linux_builds() -> None:
    """A change to the native workflow alone must not trigger the default OCI matrix."""
    linux = yaml.load(WORKFLOW.with_name("ci.yml").read_text(encoding="utf-8"), Loader=yaml.BaseLoader)
    for event in ("push", "pull_request"):
        assert f".github/workflows/{WORKFLOW.name}" in linux["on"][event]["paths-ignore"]


def test_pushes_and_pr_edits_use_the_shared_planner() -> None:
    """Both event types reach one read-only runner through the resolved CI plan."""
    workflow = yaml.load(WORKFLOW.read_text(encoding="utf-8"), Loader=yaml.BaseLoader)
    triggers = workflow["on"]
    for event in ("push", "pull_request"):
        assert "paths" not in triggers[event]
    assert "edited" in triggers["pull_request"]["types"]
    jobs = workflow["jobs"]
    plan = jobs["plan"]
    steps = {step.get("id"): step for step in plan["steps"]}
    assert "github.event.head_commit.message" in plan["if"]
    assert steps["plan"]["uses"] == "feelpp/ci-matrix-planner@v1"
    assert steps["plan"]["with"]["profile"] == "ci"
    assert "message-override" not in steps["plan"]["with"]
    assert "github-token" in steps["plan"]["with"]
    fallback = steps["inputs"]["if"]
    assert "github.base_ref == 'develop'" in fallback
    assert "steps.plan.outputs.directive_source == 'none'" in fallback
    assert "steps.inputs.outputs.homebrew" in steps["schedule"]["env"]["DEFAULT_HOMEBREW"]
    assert "steps.schedule.outputs.run_homebrew_core" in plan["outputs"]["homebrew"]
    native = [name for name, job in jobs.items() if job["runs-on"].startswith("macos-")]
    assert native == ["homebrew-core"]
    job = jobs[native[0]]
    assert job["runs-on"] == "macos-26"
    assert "strategy" not in job
    assert any(step.get("run") == "bash packaging/homebrew/ci/verify.sh" for step in job["steps"])
    assert job["needs"] == "plan"
    assert job["if"] == "needs.plan.outputs.homebrew == 'true'"
    assert workflow["permissions"] == {"contents": "read"}


@pytest.mark.parametrize(
    ("targets", "jobs", "fallback", "expected"),
    [
        (["macos:homebrew"], ["feelpp"], False, True),
        (["macos:homebrew"], ["quickstart"], False, False),
        (["macos:homebrew"], [], False, False),
        (["ubuntu:noble"], ["feelpp"], False, False),
        (["ubuntu:noble"], ["feelpp"], True, True),
    ],
)
def test_native_workflow_step(
    tmp_path: Path, targets: list[str], jobs: list[str], fallback: bool, expected: bool
) -> None:
    """Run the actual scheduler step with planner outputs and read the Actions result."""
    workflow = yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))
    step = next(s for s in workflow["jobs"]["plan"]["steps"] if s.get("id") == "schedule")
    output = tmp_path / "outputs"
    env = {
        **os.environ,
        "MODE": "components",
        "TARGETS": json.dumps(targets),
        "ENABLED_JOBS": json.dumps(jobs),
        "DEFAULT_HOMEBREW": str(fallback).lower(),
        "GITHUB_OUTPUT": str(output),
    }
    subprocess.run(
        ["bash", "-eo", "pipefail", "-c", step["run"]],
        cwd=WORKFLOW.parents[2], env=env, check=True,
    )
    lines = output.read_text(encoding="utf-8").splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("run_homebrew_core<<"))
    assert lines[start + 1] == str(expected).lower()


def test_native_only_requests_bypass_the_default_image_matrix() -> None:
    """Changing the CI target catalog also triggers the image workflow."""
    workflow = yaml.safe_load(WORKFLOW.with_name("images.yml").read_text(encoding="utf-8"))
    job = workflow["jobs"]["plan_images"]
    steps = {s.get("id"): s for s in job["steps"]}
    assert steps["ci"]["with"]["profile"] == "ci"
    assert "message-override" not in steps["ci"]["with"]
    assert steps["directives"]["if"] == "!contains(steps.ci.outputs.targets_list, 'macos:homebrew')"
    assert steps["plan"]["if"] == "steps.ci.outputs.targets_list != 'macos:homebrew'"
    assert "|| '[]'" in job["outputs"]["enabled_jobs_json"]
