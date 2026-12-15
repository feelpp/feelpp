from __future__ import annotations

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
    assert f"changed_changelogs<<EOF\n{changelog}\nEOF\n" in output


def test_structural_diff_runs_ops_checks(repo: Path) -> None:
    base = _git(repo, "rev-parse", "HEAD")
    (repo / "ops/src/tool.py").write_text("Updated tool\n", encoding="utf-8")
    _commit(repo)

    output = _classify(repo, base)

    assert "structural=true\n" in output
    assert "metadata=true\n" in output
    assert "changed_changelogs<<EOF\nEOF\n" in output


@pytest.mark.parametrize("base", ["1" * 40, "0" * 40, ""])
def test_unavailable_base_validates_current_tree(repo: Path, base: str) -> None:
    output = _classify(repo, base)

    assert "structural=true\n" in output
    assert "packaging/debian/feelpp/noble/debian/changelog\n" in output


def test_ci_ops_runs_only_tooling_and_metadata_checks() -> None:
    """Keep the native build independent and run Ops tests from the project lock."""
    workflow = yaml.load(WORKFLOW.read_text(encoding="utf-8"), Loader=yaml.BaseLoader)
    assert set(workflow["jobs"]) == {"classify", "structural", "metadata"}
    for event in ("push", "pull_request"):
        assert set(workflow["on"][event]["paths"]) == {
            "ops/**", "packaging/**", ".github/workflows/ci-ops.yml",
        }
    steps = workflow["jobs"]["structural"]["steps"]
    commands = [s["run"] for s in steps if "run" in s]
    assert any("uv run --project ops --locked" in cmd and "--extra test" in cmd for cmd in commands)
    assert all("pip install" not in cmd and "--system" not in cmd for cmd in commands)


def _homebrew_inputs(repo: Path, base: str) -> bool:
    """Exercise the native workflow's path filter against the PR merge base."""
    path = WORKFLOW.with_name("ci-homebrew.yml")
    workflow = yaml.safe_load(path.read_text(encoding="utf-8"))
    step = next(s for s in workflow["jobs"]["plan"]["steps"] if s.get("id") == "inputs")
    output = repo / "homebrew-output"
    output.touch()
    env = {
        **os.environ,
        "BASE_SHA": base,
        "HEAD_SHA": _git(repo, "rev-parse", "HEAD"),
        "GITHUB_OUTPUT": str(output),
    }
    subprocess.run(["bash", "-eo", "pipefail", "-c", step["run"]], cwd=repo, env=env, check=True)
    return "homebrew=true\n" in output.read_text(encoding="utf-8")


@pytest.mark.parametrize(
    "filename",
    [
        ".github/workflows/ci-homebrew.yml",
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

    assert _homebrew_inputs(repo, base)


def test_ops_workflow_change_does_not_select_homebrew(repo: Path) -> None:
    """Changing tooling CI alone must leave the macOS runner idle."""
    base = _git(repo, "rev-parse", "HEAD")
    path = repo / ".github/workflows/ci-ops.yml"
    path.parent.mkdir(parents=True)
    path.write_text("name: CI Ops\n", encoding="utf-8")
    _commit(repo)
    assert not _homebrew_inputs(repo, base)
    assert "structural=true\n" in _classify(repo, base)


def test_unrelated_diff_keeps_ops_checks_off(repo: Path) -> None:
    """Unrelated paths must select neither Ops checks nor a native build."""
    base = _git(repo, "rev-parse", "HEAD")
    (repo / "README.md").write_text("Example\n", encoding="utf-8")
    _commit(repo)
    output = _classify(repo, base)
    assert not _homebrew_inputs(repo, base)
    for key in ("metadata", "structural"):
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
    assert not _homebrew_inputs(repo, base)
    output = _classify(repo, base, is_pr=True)
    assert "structural=false\n" in output
