# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Exercise the launcher release gates without a GitHub token or a package upload."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

WORKFLOW = Path(__file__).resolve().parents[2] / ".github/workflows/pkg-feelpp-cli.yml"
CONFIG = yaml.load(WORKFLOW.read_text(encoding="utf-8"), Loader=yaml.BaseLoader)
JOBS = CONFIG["jobs"]
NEEDS_JQ = pytest.mark.skipif(shutil.which("jq") is None, reason="Workflow checks require jq")


def test_installation_matrix_includes_minimum_python() -> None:
    """Keep the oldest tested installation aligned with the launcher requirement."""
    versions = JOBS["install"]["strategy"]["matrix"]["python"]
    assert versions == ["3.11", "3.12", "3.15"]


def test_only_manual_release_from_develop_can_publish() -> None:
    """Normal CI and solver releases must never request PyPI credentials."""
    events = CONFIG["on"]
    assert set(events) == {"pull_request", "push", "workflow_dispatch"}
    assert events["workflow_dispatch"]["inputs"]["publish_version"]["default"] == ""
    assert CONFIG["permissions"] == {"contents": "read"}
    assert [k for k, v in JOBS.items() if "id-token" in v.get("permissions", {})] == ["publish"]
    publish = JOBS["publish"]
    assert publish["permissions"] == {"id-token": "write"}
    assert publish["environment"] == "pypi-feelpp-cli"
    assert set(publish["needs"]) == {"build", "install"}
    assert set(publish["if"].split(" && ")) == {
        "github.event_name == 'workflow_dispatch'",
        "github.repository == 'feelpp/feelpp'",
        "github.ref == 'refs/heads/develop'",
        "inputs.publish_version != ''",
        "inputs.publish_version == needs.build.outputs.version",
    }
    download, upload = publish["steps"]
    assert download["uses"].startswith("actions/download-artifact@")
    assert download in JOBS["install"]["steps"]
    assert download["with"]["artifact-ids"] == "${{ needs.build.outputs.artifact_id }}"
    assert download["with"]["digest-mismatch"] == "error"
    assert upload["uses"].startswith("pypa/gh-action-pypi-publish@")
    assert "with" not in upload


def run_step(script: str, **values: str) -> subprocess.CompletedProcess[str]:
    """Supply local fixtures in place of remote services."""
    return subprocess.run(
        ["bash", "-euo", "pipefail", "-c", script],
        env={"PATH": os.environ["PATH"], **values},
        text=True,
        check=False,
        capture_output=True,
        timeout=10,
    )


@NEEDS_JQ
@pytest.mark.parametrize(
    ("ref", "reviewers", "expected"),
    [
        ("refs/heads/develop", [], False),
        ("refs/heads/feature", [{"type": "User", "id": 1}], False),
        ("refs/heads/develop", [{"type": "User", "id": 1}], True),
    ],
)
def test_deployment_requires_reviewers(ref: str, reviewers: list[dict], expected: bool) -> None:
    """Only the development branch with a reviewer may request publication."""
    gate = next(step for step in JOBS["build"]["steps"] if "GH_TOKEN" in step.get("env", {}))
    fixture = {"protection_rules": [{"type": "required_reviewers", "reviewers": reviewers}]}
    result = run_step(
        'gh() { echo "$FIXTURE"; }\n' + gate["run"],
        FIXTURE=json.dumps(fixture),
        GITHUB_REPOSITORY="feelpp/feelpp",
        GITHUB_REF=ref,
    )
    assert (result.returncode == 0) == expected, result.stderr


def test_solver_version_cannot_request_a_launcher_release() -> None:
    """Reject the solver version before invoking the build backend."""
    package = next(step for step in JOBS["build"]["steps"] if step.get("id") == "package")
    result = run_step(
        'uv() { case "$1" in lock) return 0 ;; run) echo 0.1.0 ;; *) exit 99 ;; esac; }\n'
        + package["run"],
        REQUESTED="0.112.1",
    )
    assert result.returncode == 1
    assert "launcher version 0.1.0" in result.stdout


@NEEDS_JQ
@pytest.mark.parametrize("change", ["none", "wrong_hash", "yanked", "missing", "extra"])
def test_verify_public_files(change: str) -> None:
    """Compare the two tested files with a local PyPI response."""
    wheel = {"filename": "feelpp_cli-0.1.0-py3-none-any.whl", "digests": {"sha256": "a" * 64}}
    source = {"filename": "feelpp_cli-0.1.0.tar.gz", "digests": {"sha256": "b" * 64}}
    files = [dict(wheel, yanked=False), dict(source, yanked=False)]
    if change == "wrong_hash":
        files[0]["digests"]["sha256"] = "c" * 64
    elif change == "yanked":
        files[1]["yanked"] = True
    elif change == "missing":
        files.pop()
    elif change == "extra":
        files.append(dict(source, filename="extra.tar.gz", yanked=False))
    response = {"info": {"name": "feelpp-cli", "version": "0.1.0"}, "urls": files}
    result = run_step(
        'curl() { echo "$FIXTURE"; }\n' + JOBS["verify"]["steps"][0]["run"],
        FIXTURE=json.dumps(response),
        VERSION="0.1.0",
        WHEEL="a" * 64,
        SDIST="b" * 64,
    )
    assert (result.returncode == 0) == (change == "none"), result.stderr
