# `feelpp-ops`

`ops/` is the home of Feel++ Python operational tooling.

Current commands:

- `fpp-pkg` (preferred)
- `fpp-spack` (preferred alias for `fpp-pkg spack`)
- `fpp-version` (preferred)
- `fpp-dev` (preferred)

Canonical backend entry points:

- `fpp-pkg debian ...`
- `fpp-pkg spack ...`
- `fpp-pkg image ...`

To prepare a standalone C++ release archive from the current checkout, run
`fpp-pkg source --repo-root "$PWD" --output-dir dist-core`. See the
[core source guide](../packaging/homebrew/core.md) for the inputs and offline build check.
For a stable release, [configure the tap](../packaging/homebrew/core.md#update-the-stable-formula)
once. `fpp-version bump` edits private copies of the version files and
`Formula/feelpp.rb`. It checks the source archive layout, SHA-256 and Git tree
before applying changes, including when reusing an existing archive.
`fpp-version release` copies the archive and checksum to a private directory,
verifies those copies and uploads them.

The GitHub changelog covers changes since the previous tag.
`fpp-version release` appends newly identified contributors to `.zenodo.json`
and `codemeta.json`. Existing credits keep their order and details, including
affiliations. Missing notes leave those credits intact.

The release skips bots, failed profile lookups and profiles without a display
name. A later sync can add the person once a name is available. If an earlier
release already credited the GitHub login, that entry stays in place. Matching
also checks creators and authors, recognizes both name orders and preserves
Unicode spelling in the output.

If new credits change the prepared Homebrew tree, the release stops before
tagging. Review and commit the metadata, then repeat `fpp-version bump` to
regenerate the archive, checksum and formula together.

Internal package layout:

- shared workspace/repository helpers live under `feelpp.pkg.core`
- backend-specific command and context code lives under `feelpp.pkg.backends.debian` and `feelpp.pkg.backends.spack`
- `feelpp.pkg.cli_commands` remains as a compatibility shim while imports transition

Current top-level Debian commands such as `fpp-pkg job ...` and
`fpp-pkg build ...` remain available as compatibility aliases while the CLI
transitions to explicit backend grouping.

Current Python namespaces:

- `feelpp.pkg`
- `feelpp.ops.common`
- `feelpp.ops.dev`

Planned later namespaces:

- `feelpp.dataset`

## Run a first simulation

The [`feelpp-cli` launcher](cli/README.md) provides `fpp` and the example
catalog in `feelpp.simulate`. From the Feel++ repository root, install it
separately with `uv tool install ./ops/cli`. Install `feelpp-ops` only if you
also need the maintenance commands.

## Development

From the repository root, use the locked Ops environment. CI Ops runs the same
test command with Python 3.11. The `test` extra includes pytest.

```bash
uv sync --project ops --locked --python 3.11 --extra test
uv run --project ops --locked --python 3.11 --extra test fpp-pkg --help
uv run --project ops --locked --python 3.11 --extra test fpp-version --help
uv run --project ops --locked --python 3.11 --extra test python -m pytest -q ops/tests
```

Activate `ops/.venv` to run the commands below directly in your shell.

`fpp-version` uses the repository root [`feelpp.version.cmake`](../feelpp.version.cmake)
as the upstream source of truth and per-component `package_revision` metadata from
[`packaging/manifest/components.toml`](../packaging/manifest/components.toml) to
derive package versions across all configured distros/flavors. Optional
`package_revision_by_dist` overrides let you bump selected distros without
changing the default revision fallback. Use:

```bash
fpp-version show
fpp-version sync
fpp-version sync --dist noble --dry-run
fpp-version revision bump --dist noble --dist trixie --dry-run
fpp-version publications --pretty
fpp-version publications --pretty --rows 10 --since 2026-01-01
fpp-version release 0.111.0-preview.13 --dist noble --dist trixie --dry-run
fpp-version release 0.111.0-preview.13 --dist noble --dist trixie --dry-run --pretty
fpp-version release 0.111.0 --dist noble --dist trixie --spack openmpi5 --dry-run --pretty
fpp-version release 0.111.0 --dist noble --dist trixie --spack openmpi5 --pretty
fpp-version release 0.112.0 --previous-tag v0.111.0 --dist noble --dist trixie --spack openmpi5 --dry-run --pretty
fpp-version release 0.111.0-preview.13 --dist noble --dist trixie --dry-run --pretty --publications-rows 10 --publications-since 2026-01-01
```

to inspect the desired package versions and then align Debian changelog heads with
that central version state. Upstream GitHub releases stay tied to the upstream
semantic version, while `--dist` lets release validation and notes cover only the
distros shipped in that release.

The checkout determines how `fpp-version release` interprets `1.2.3-1`. An exact
upstream match takes precedence. Otherwise, a packaging update must match every
selected package version. Publication uses the same decision when updating
`CITATION.cff`, `codemeta.json` and `.zenodo.json`.

| Checkout version | Selected Debian version | Release tag | Citation version |
| --- | --- | --- | --- |
| `1.2.3` | `1.2.3-1` | `pkg/1.2.3-1` | `v1.2.3` |
| `1.2.3-1` | `1.2.3~1-1` | `v1.2.3-1` | `v1.2.3-1` |

Packaging updates omit source recipes. A Debian revision alone leaves citation
versions unchanged. New contributors can still trigger a metadata update.

### Preview a GitHub release

Start from the clean, pushed release checkout. For a stable release with a
[prepared Homebrew tap](../packaging/homebrew/core.md#update-the-stable-formula),
run the following example from the repository root with the matching version,
previous tag and local tap path.

```sh
uv run --project ops --locked --python 3.11 fpp-version release 0.112.1 \
  --previous-tag v0.112.0 --tap "$FEELPP_HOMEBREW_TAP" --dry-run --pretty
```

The dry run checks the release inputs without creating a tag, publishing assets
or updating the tap. After the plan summary, `--pretty` prints the Markdown that
would go to GitHub. Omit `--pretty` and pipe the JSON to `jq -r .release_notes`
to save just the body. The installation guide links to the available methods.

| Section | What appears in the release |
| --- | --- |
| Packaging | Selected Debian and Ubuntu suites, APT channel and exact package versions. The C++ command appears where the index includes the matching `libfeelpp-dev`. Suites share commands only when their packages match. |
| Recipes | With `--tap` or `FEELPP_HOMEBREW_TAP`, the verified Apple Silicon core archive, checksum and conditional tap commands. Native Spack builds appear for macOS and Linux when the upstream checkout contains the environment manifest and both CMake presets. |
| Containers | Linux x86-64 Docker and Apptainer commands for the verified registry tags, including the actual `-sif` or `_sif` suffix. Add `--spack openmpi5` to check and list the rolling full Docker image separately from native Spack builds. |

Suite versions come from the [packaging catalog](../.github/plan-ci.json).
The JSON fields `package_notes`, `generated_notes_preview` and `publication_notes`
provide the installation guide, GitHub changes and HAL publications separately.
The body skips unavailable sections. Each `container_checks` entry records the
successful `verified_ref` alongside the original `candidate_refs`.

If `CMakePresets.json` is unreadable or either preset collection is missing or
isn't a list, the guide omits the native Spack instructions. It ignores individual
entries with invalid names and keeps platforms with valid configure and build
presets. The APT, Homebrew and container checks still run as requested.

Python callers can continue passing Markdown to
`feelpp.ops.version.models.ReleasePlan` through `package_notes=` or its original
positional argument. Read `plan.package_notes` for that guide and
`plan.release_notes` for the complete GitHub body.

Use `--previous-tag` to pin the release notes baseline, including when the
previous release tag is outside the current branch's ancestry. Otherwise, the
baseline is selected automatically from tags merged into `HEAD`.

`publications --pretty` harvests recent HAL records from the `FEEL` and
`CEMOSIS` collections and renders them as a Markdown section that can be added
to release notes or discussion posts. Use `--rows` to change how many
publications are shown and `--since` to limit the slice to a release-specific
window. The release command mirrors those controls with
`--publications-rows` and `--publications-since`. The default HAL publication
settings live in [`ops/pyproject.toml`](./pyproject.toml).

### Shared operational tools

The `feelpp.ops.common` namespace is the shared home for cross-tool support
code such as naming, future logging helpers, and execution/runtime helpers.

The `fpp-spack` alias is the first backend-specific convenience entry point. In
Phase 0 it exposed the repository-owned Spack environment scaffolding under
`packaging/spack/` and the initial `spack env` inspection commands. It now also
has a small local workflow surface:

```bash
fpp-spack doctor
fpp-spack doctor --json
fpp-spack init
fpp-spack list
eval "$(fpp-spack activate openmpi)"
eval "$(fpp-spack activate cpu/openmpi)"
```

`doctor` checks the local Spack executable, config/cache paths, shared manifests,
and optional selected environment. It prints human-readable output by default;
use `--json` for the machine-readable payload. `init` creates local Spack
config/cache paths and writes a shell setup helper; it only clones Spack or
`spack/spack-packages` when `--install-spack` or `--install-spack-packages` is
passed. `list` reports repository-owned environments and their configured views.
`activate` is a `fpp-spack` command that selects a Feel++ Spack environment such
as `openmpi` or `cpu/openmpi`; it prints shell code because a child process
cannot directly modify the parent shell.

`fpp-dev` owns generated developer-environment files. Dev Container profiles are
derived from the `images` profile in [`.github/plan-ci.json`](../.github/plan-ci.json)
and written under `.devcontainer/<profile>/devcontainer.json`, with the root
`.devcontainer/devcontainer.json` kept as the default profile. Use:

```bash
fpp-dev devcontainer list
fpp-dev devcontainer generate --all
fpp-dev devcontainer validate
```

to inspect, regenerate, and check the committed Dev Container profiles and
matching `CMakeUserPresets.json` container presets.

It now also exposes generic `image` commands plus the `spack image` alias for
CI-oriented Docker generation. Use:

```bash
fpp-pkg image targets
fpp-pkg image bake --target ubuntu:noble
fpp-pkg image bake --target debian:trixie
fpp-pkg image bake --target spack:openmpi5
```

for repo-owned OCI planning and bake-file generation, and:

```bash
fpp-spack image targets
fpp-spack image bake --target spack:openmpi5
```

to generate a bake-ready Docker context and `docker-bake.json` file under the
packaging job root. The generated target is keyed by the `images` profile in
[`.github/plan-ci.json`](../.github/plan-ci.json) so OCI image generation stays
aligned across Ubuntu, Debian, and Spack targets.

The default Spack image and full CI build use OpenMPI 5. See the
[Spack CI inputs](../packaging/spack/README.md#selecting-a-spack-ci-build)
for component builds and the explicit OpenMPI 4 target.

The Python tooling in `ops/` should stay source-only. Generated artifacts such
as `.pytest_cache`, `__pycache__`, and `*.egg-info` must not be kept here.

## Docker authentication for package builds

The [Docker packaging workflow](../.github/workflows/pkg-docker.yml) gives each
job a private `DOCKER_CONFIG` under `RUNNER_TEMP` before Docker setup. Both
`feelpp` and `feelpp-dev` use the same login within that job. This lets one
distribution log out of GHCR while another is still pushing images on the
same host. Keep automatic logout enabled.

Run the isolation checks without building or publishing images. The logout
test uses the Docker CLI with dummy credentials and needs no daemon or registry.

```bash
uv run --project ops --locked --extra test python -m pytest -q ops/tests/test_ci_pkg_docker.py
```

## Select the macOS core check

The [Homebrew workflow](../.github/workflows/ci-homebrew.yml) builds the native
Feel++ core. CI Ops validates the tooling and packaging metadata.
Use `targets=macos:homebrew` and `only=feelpp` on separate lines in a commit
message or PR body. The [Homebrew CI guide](../packaging/homebrew/ci/README.md)
shows the full selection, PR precedence and local verification steps.

The shared planner resolves the target names in `profiles.ci.targets`.
`feelpp.ops.ci.workflow_plan` separates the native `run_homebrew_core` flag
before looking up Linux rows in `profiles.ci.imageCatalogProfile`. This keeps
macOS out of the OCI catalog and preserves the Linux matrices in a mixed request.
