# SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@cemosis.fr>
# SPDX-FileCopyrightText: 2026 University of Strasbourg
# SPDX-License-Identifier: LGPL-3.0-or-later

"""Check Docker credential isolation on shared packaging runners."""

from __future__ import annotations

import base64
import json
from pathlib import Path
import shutil
import subprocess

import pytest
import yaml


WORKFLOW = Path(__file__).resolve().parents[2] / ".github/workflows/pkg-docker.yml"


def _job_config(runner_temp: Path) -> Path:
    """Run the workflow setup and read the Docker configuration visible to later steps."""
    steps = yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))["jobs"]["docker"]["steps"]
    configs = [step for step in steps if "DOCKER_CONFIG=" in step.get("run", "")]
    assert len(configs) == 1, "Export one private DOCKER_CONFIG for the whole job"
    setup = configs[0]
    for step in steps[: steps.index(setup)]:
        assert not step.get("uses", "").startswith("docker/"), "Isolate Docker before setup"

    env_file = runner_temp / "github-env"
    env_file.write_text("", encoding="utf-8")
    subprocess.run(
        ["bash", "-eo", "pipefail", "-c", setup["run"]],
        env={"RUNNER_TEMP": str(runner_temp), "GITHUB_ENV": str(env_file)},
        check=True,
    )
    key, value = env_file.read_text(encoding="utf-8").rstrip().split("=", 1)
    assert key == "DOCKER_CONFIG"
    directory = Path(value)
    assert directory.parent == runner_temp
    assert directory.stat().st_mode & 0o777 == 0o700
    return directory / "config.json"


def test_docker_jobs_get_private_configs(tmp_path: Path) -> None:
    """Even jobs sharing a temporary directory must start with separate, empty GHCR entries."""
    first = _job_config(tmp_path)
    second = _job_config(tmp_path)

    assert first != second
    for config in (first, second):
        assert json.loads(config.read_text(encoding="utf-8")) == {"auths": {"ghcr.io": {}}}


def test_docker_logout_preserves_other_job_login(tmp_path: Path) -> None:
    """A completed job must only remove its own login while the next image is building."""
    docker = shutil.which("docker")
    if not docker:
        pytest.skip("Docker CLI unavailable")
    first = _job_config(tmp_path)
    second = _job_config(tmp_path)
    auth = base64.b64encode(b"example:dummy").decode("ascii")
    dummy = {"auths": {"registry.invalid": {"auth": auth}}}
    for config in (first, second):
        config.write_text(json.dumps(dummy), encoding="utf-8")

    subprocess.run(
        [docker, "logout", "registry.invalid"],
        env={
            "HOME": str(tmp_path),
            "PATH": "",
            "DOCKER_CONFIG": str(first.parent),
            "DOCKER_HOST": "unix:///nonexistent-docker.sock",
        },
        check=True,
    )

    assert "registry.invalid" not in json.loads(first.read_text(encoding="utf-8")).get("auths", {})
    assert json.loads(second.read_text(encoding="utf-8")) == dummy
