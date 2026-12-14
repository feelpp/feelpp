# `feelpp-ops`

`ops/` is the home of Feel++ Python operational tooling.

Current commands:

- `fpp` (run packaged examples)
- `fpp-pkg` (preferred)
- `fpp-spack` (preferred alias for `fpp-pkg spack`)
- `fpp-version` (preferred)
- `fpp-dev` (preferred)

Canonical backend entry points:

- `fpp-pkg debian ...`
- `fpp-pkg spack ...`
- `fpp-pkg image ...`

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
- `feelpp.simulate`

Planned later namespaces:

- `feelpp.dataset`

## Run a first simulation

On Linux x86-64, use Python 3.10 or later. From the root of this Feel++
checkout, install the launcher once with [uv](https://docs.astral.sh/uv/getting-started/installation/).
This installs the commands provided by `feelpp-ops` in an isolated environment.

```bash
uv tool install ./ops
fpp list
```

If your shell cannot find `fpp`, check that the directory printed by
`uv tool dir --bin` is on your `PATH`. To try the launcher from this checkout
without installing a persistent command, run `uvx --from ./ops fpp info`.

<details>
<summary>Install with pipx or pip instead</summary>

Choose one installer. With pipx, run

```bash
pipx install ./ops
fpp list
```

With pip, use a dedicated virtual environment. Repeat the activation command
in each new shell before using `fpp`.

```bash
python3 -m venv "$HOME/.venvs/feelpp-ops"
. "$HOME/.venvs/feelpp-ops/bin/activate"
python -m pip install ./ops
fpp list
```

</details>

Open a working directory and run the Solid cantilever example. The launcher
uses the installed [APT packages](https://docs.feelpp.org/user/latest/install/get.html#apt),
a verified Apptainer SIF in the current directory or a cached Docker image,
in that order. Install at least one of these runtimes first.
If the Docker client cannot reach its engine, automatic selection can use
Apptainer instead. Run `fpp info` to check availability. An explicit
`--runtime docker --dry-run` still shows the command with Docker stopped.

```bash
fpp run solid cantilever
```

The global `directory=toolboxes/solid/cantilever` in the packaged CFG puts this
case under `./feelppdb/toolboxes/solid/cantilever/`. With the default settings
for a single process, look in `np_1/solid.exports/` for the displacement and
stresses. To choose another case directory, use a fresh path.

```bash
fpp run solid cantilever --output ./another-run
```

This writes directly under `./another-run/`, including the usual `np_1/`
subdirectory. The launcher creates missing parents and refuses an existing
case directory, even an empty one. Native execution reads the installed CFG.
For the native Ubuntu 24.04 packages in this release, the cantilever example
uses `--solid.pc-type=lu`. The GAMG preconditioner in the shipped CFG can
fail before the first iteration. The launcher leaves the installed CFG intact.
This override applies only to the packaged native solver on that profile.

For containers and previews without native packages, the catalog records the
same CFG directory. The host case directory is mounted at `/results`.
Only the solver receives `--directory`, with the absolute case path on the
host or `/results` in the container.

Use `fpp run solid cantilever --dry-run` to print the commands without
creating output, downloading images or running the solver. Local SIF files
are checked even for previews.

To see the exact command and run it, add `--verbose` (or `-v`).
Choose a fresh output directory for a second run.

```bash
fpp run solid cantilever --verbose --output ./beam
```

The launcher prints each confirmed image pull and the solver or container
command to standard error just before execution. Paths with spaces are quoted
for a POSIX shell. With `--dry-run`, only the preview is printed.

Override detection with `--runtime native`,
`--runtime docker` or `--runtime apptainer`. This example supports
`--profile noble`, `resolute` and `trixie`. A native run must match the host.
Spack MPICH provides the core only. Open MPI 5 uses a separate layout.

The launcher asks before downloading an image and never installs APT packages.
If preparation is needed in a non-interactive shell, it prints the setup
commands and exits with status 2. A completed launch returns the solver status.

## Check the environment and use Slurm

`fpp info` checks for the native solver and case files, the Docker engine and
cached images, Apptainer and verified SIFs, and Slurm clients in the current
shell. It also reports whether `SLURM_JOB_ID` is set. These checks do not
submit a job, contact a registry or test access to compute nodes.

Run the check after loading any modules you need. For a native installation
outside `/usr`, put `feelpp_toolbox_solid` on `PATH` and check its version.
Use `--runtime native` without `--profile` to select this installation explicitly.
The launcher looks for the CFG below the same prefix in `share/feelpp/data`
or in `FEELPP_DATADIR`. For a shared release image, set `FEELPP_SIF` to its
path. The launcher checks its SHA-256 against the supported release images.

Work in a shared directory. The working directory, output, executable and
case files or SIF must be accessible on the compute node. Preview a native
run and an Apptainer submission before choosing one.

```bash
fpp run solid cantilever --runtime native --slurm --dry-run
fpp run solid cantilever --runtime apptainer --slurm sbatch --dry-run
```

Remove `--dry-run` to proceed. `--slurm` uses [srun](https://slurm.schedmd.com/srun.html)
and waits for the task. `--slurm sbatch` submits a [batch job](https://slurm.schedmd.com/sbatch.html)
and returns the submission status. Check the job output in the case directory
(`slurm-<job-id>.out` by default) for completion. Both modes request one task
on one node. Set `--partition`, `--account` or `--time` if required by the site.
Automatic selection under Slurm considers packaged native builds and Apptainer.
Docker is available for local runs only.

## Maintain the simulation catalog

`fpp catalog` exports the JSON file shipped in `feelpp.simulate` for the manuals.
For a new release, check the selected targets in `.github/plan-ci.json`, the
published package versions, the OCI manifest digests and the SIF layer digests.
Copy the global CFG `directory` into each example and run the catalog test.
Keep post-release images tied to their own commits. Only enable an example for
a profile after checking its executable and case files there.

## Development

For an editable install with test dependencies, start at the repository root
and use a fresh development environment.

```bash
uv venv .venv-ops
uv pip install --python .venv-ops/bin/python -e 'ops[test]'
. .venv-ops/bin/activate
fpp-pkg --help
fpp-version --help
python -m pytest -q ops/tests
```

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
distros shipped in that release. `release --dry-run --pretty` shows the explicit
Feel++ packaging availability notes, install/pull commands for the released
distros, plus GitHub-generated release notes preview, without the lower-level
validation detail blocks. Flavor and distro release versions are sourced from
the packaging catalog in [`.github/plan-ci.json`](../.github/plan-ci.json).
Use `--spack openmpi5` to verify the published Spack full image and include its
Docker pull command in the release notes. Spack image tags track the branch and
are not versioned like the Noble and Trixie package images.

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
fpp-pkg image bake --target spack:openmpi
```

for repo-owned OCI planning and bake-file generation, and:

```bash
fpp-spack image targets
fpp-spack image bake --target spack:openmpi
```

to generate a bake-ready Docker context and `docker-bake.json` file under the
packaging job root. The generated target is keyed by the `images` profile in
[`.github/plan-ci.json`](../.github/plan-ci.json) so OCI image generation stays
aligned across Ubuntu, Debian, and Spack targets.

The Python tooling in `ops/` should stay source-only. Generated artifacts such
as `.pytest_cache`, `__pycache__`, and `*.egg-info` must not be kept here.
