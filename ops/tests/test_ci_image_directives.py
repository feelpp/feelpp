"""Check the override passed to the image planner for each workflow event."""

import os
from pathlib import Path
import subprocess

import pytest
import yaml


WORKFLOW = Path(__file__).resolve().parents[2] / ".github/workflows/images.yml"


@pytest.mark.parametrize(
    ("event", "targets", "expected"),
    [
        ("pull_request", "", ""),
        ("push", "", "message=targets=env-current"),
        ("workflow_dispatch", "", "message=targets=env-current"),
        ("workflow_dispatch", "spack:openmpi5", "message=targets=spack:openmpi5"),
    ],
)
def test_image_planner_override(
    tmp_path: Path, event: str, targets: str, expected: str,
) -> None:
    """A forced default would hide the PR's targets from ci-matrix-planner."""
    workflow = yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))
    steps = {
        step["id"]: step for step in workflow["jobs"]["plan_images"]["steps"] if "id" in step
    }
    inputs = {"${{ github.event_name }}": event, "${{ inputs.targets }}": targets}
    env = {name: inputs[value] for name, value in steps["directives"]["env"].items()}
    output = tmp_path / "github-output"
    output.touch()
    subprocess.run(
        ["bash", "-e", "-c", steps["directives"]["run"]],
        env={**os.environ, **env, "GITHUB_OUTPUT": str(output)},
        check=True, capture_output=True, text=True,
    )
    assert output.read_text(encoding="utf-8").strip() == expected
    assert steps["plan"]["with"]["message-override"] == "${{ steps.directives.outputs.message }}"
