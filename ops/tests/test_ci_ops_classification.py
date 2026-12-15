from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess

import pytest
import yaml


WORKFLOW = Path(__file__).resolve().parents[2] / ".github/workflows/ci-ops.yml"


def _git(repo: Path, *args: str) -> str:
    return subprocess.check_output(["git", "-C", str(repo), *args], text=True).strip()


def _commit(repo: Path) -> str:
    _git(repo, "add", ".")
    _git(
        repo, "-c", "user.name=CI Test", "-c", "user.email=ci@example.invalid",
        "-c", "commit.gpgsign=false", "commit", "-qm", "Test change",
    )
    return _git(repo, "rev-parse", "HEAD")


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    _git(tmp_path, "init", "-q")
    for name in (
        "ops/README.md",
        "ops/src/tool.py",
        "packaging/debian/feelpp/noble/debian/changelog",
    ):
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("Initial content\n", encoding="utf-8")
    _commit(tmp_path)
    return tmp_path


def _classify(repo: Path, base: str, *, is_pr: bool = False) -> str:
    workflow = yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))
    step = next(
        step for step in workflow["jobs"]["classify"]["steps"]
        if step.get("id") == "classify"
    )
    output = repo / "github-output"
    env = {
        **os.environ,
        "IS_PR": str(is_pr).lower(),
        "BASE_SHA": base,
        "HEAD_SHA": _git(repo, "rev-parse", "HEAD"),
        "GITHUB_OUTPUT": str(output),
    }
    subprocess.run(["bash", "-e", "-o", "pipefail", "-c", step["run"]],
                   cwd=repo, env=env, check=True, capture_output=True, text=True)
    return output.read_text(encoding="utf-8")


def test_metadata_diff_does_not_run_structural_checks(repo: Path) -> None:
    base = _git(repo, "rev-parse", "HEAD")
    changelog = "packaging/debian/feelpp/noble/debian/changelog"
    (repo / changelog).write_text("Updated metadata\n", encoding="utf-8")
    _commit(repo)

    output = _classify(repo, base)

    assert "structural=false\n" in output
    assert "metadata=true\n" in output
    assert "homebrew=false\n" in output
    assert f"changed_changelogs<<EOF\n{changelog}\nEOF\n" in output


def test_structural_diff_runs_ops_checks(repo: Path) -> None:
    base = _git(repo, "rev-parse", "HEAD")
    (repo / "ops/src/tool.py").write_text("Updated tool\n", encoding="utf-8")
    _commit(repo)

    output = _classify(repo, base)

    assert "structural=true\n" in output
    assert "metadata=true\n" in output
    assert "homebrew=false\n" in output
    assert "changed_changelogs<<EOF\nEOF\n" in output


@pytest.mark.parametrize("base", ["1" * 40, "0" * 40, ""])
def test_unavailable_base_validates_current_tree(repo: Path, base: str) -> None:
    output = _classify(repo, base)

    assert "structural=true\n" in output
    assert "packaging/debian/feelpp/noble/debian/changelog\n" in output


@pytest.mark.parametrize(
    "filename",
    [
        ".github/workflows/ci-ops.yml",
        "packaging/homebrew/core.cmake",
        "packaging/homebrew/ci/verify.sh",
        "ops/src/feelpp/pkg/build/core_source.py",
        "ops/src/feelpp/pkg/build/archive.py",
        "ops/src/feelpp/pkg/cli_commands/source.py",
        "feelpp/cmake/modules/Feel++Config.cmake.in",
        "feelpp/cmake/modules/FeelppContribConfig.cmake",
        "feelpp/contrib/CMakeLists.txt",
    ],
)
def test_homebrew_inputs_select_the_native_default(repo: Path, filename: str) -> None:
    """Keep automatic validation for develop PRs with no CI directives."""
    base = _git(repo, "rev-parse", "HEAD")
    path = repo / filename
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("Updated input\n", encoding="utf-8")
    _commit(repo)

    assert "homebrew=true\n" in _classify(repo, base)


def test_unrelated_diff_keeps_ops_checks_off(repo: Path) -> None:
    """The broader event filters must only run the planner for unrelated changes."""
    base = _git(repo, "rev-parse", "HEAD")
    (repo / "README.md").write_text("Example\n", encoding="utf-8")
    _commit(repo)
    output = _classify(repo, base)
    for key in ("metadata", "structural", "homebrew"):
        assert f"{key}=false\n" in output


def test_pr_ignores_homebrew_changes_only_on_the_base_branch(repo: Path) -> None:
    """A moving develop branch must not opt an unrelated PR into a native build."""
    common = _git(repo, "rev-parse", "HEAD")
    path = repo / "packaging/homebrew/core.cmake"
    path.parent.mkdir(parents=True)
    path.write_text("New input on develop\n", encoding="utf-8")
    base = _commit(repo)
    _git(repo, "checkout", "--detach", common)
    (repo / "README.md").write_text("PR change\n", encoding="utf-8")
    _commit(repo)
    output = _classify(repo, base, is_pr=True)
    assert "homebrew=false\n" in output
    assert "structural=false\n" in output


def test_pushes_and_pr_edits_use_the_shared_planner() -> None:
    """Both event types reach one read-only runner through the resolved CI plan."""
    workflow = yaml.load(WORKFLOW.read_text(encoding="utf-8"), Loader=yaml.BaseLoader)
    triggers = workflow["on"]
    for event in ("push", "pull_request"):
        assert "paths" not in triggers[event]
    assert "edited" in triggers["pull_request"]["types"]
    jobs = workflow["jobs"]
    classify = jobs["classify"]
    steps = {step.get("id"): step for step in classify["steps"]}
    assert "github.event.head_commit.message" in classify["if"]
    assert steps["plan"]["uses"] == "feelpp/ci-matrix-planner@v1"
    assert steps["plan"]["with"]["profile"] == "ci"
    assert "message-override" not in steps["plan"]["with"]
    assert "github-token" in steps["plan"]["with"]
    fallback = steps["schedule"]["env"]["DEFAULT_HOMEBREW"]
    assert "github.base_ref == 'develop'" in fallback
    assert "steps.plan.outputs.directive_source == 'none'" in fallback
    assert "steps.classify.outputs.homebrew == 'true'" in fallback
    assert "steps.schedule.outputs.run_homebrew_core" in classify["outputs"]["homebrew"]
    native = [name for name, job in jobs.items() if job["runs-on"].startswith("macos-")]
    assert native == ["homebrew-core"]
    job = jobs[native[0]]
    assert job["runs-on"] == "macos-26"
    assert "strategy" not in job
    assert job["needs"] == "classify"
    assert job["if"] == "needs.classify.outputs.homebrew == 'true'"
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
    step = next(s for s in workflow["jobs"]["classify"]["steps"] if s.get("id") == "schedule")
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
