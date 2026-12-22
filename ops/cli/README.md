# Run Feel++ examples with `fpp`

`feelpp-cli` installs the `fpp` command and a catalog of examples. It has no
Python runtime dependencies. Running a simulation requires a native Feel++
installation or a supported container. The launcher and the solver have
independent versions. Run `fpp list` to see the examples for Feel++ 0.112.0.

## Install the launcher

On Linux x86-64, use Python 3.10 or later. From the root of this Feel++
checkout, install the launcher once with [uv](https://docs.astral.sh/uv/getting-started/installation/).
If `uv tool list` shows an older `feelpp-ops` providing `fpp`, first run
`uv tool uninstall feelpp-ops`. To keep the maintenance commands, reinstall
them with `uv tool install ./ops` from this checkout.

```bash
uv tool install ./ops/cli
fpp list
```

If your shell cannot find `fpp`, check that the directory printed by
`uv tool dir --bin` is on your `PATH`. To try the launcher from this checkout
without installing a persistent command, run `uvx --from ./ops/cli fpp info`.

<details>
<summary>Install with pipx or pip instead</summary>

Choose one installer. With pipx, run

```bash
pipx install ./ops/cli
fpp list
```

With pip, use a dedicated virtual environment. Repeat the activation command
in each new shell before using `fpp`.

```bash
python3 -m venv "$HOME/.venvs/feelpp-cli"
. "$HOME/.venvs/feelpp-cli/bin/activate"
python -m pip install ./ops/cli
fpp list
```

</details>

## Run a first simulation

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
case directory, even an empty one. The native cantilever uses the installed CFG.
For native runs, choose a path without spaces or shell characters, including
its parent directories. The native expression compiler needs a simple path.
The launcher checks it before creating the directory or submitting a job.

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
command to standard error just before execution. Container runs can use host
paths with spaces. With `--dry-run`, only the preview is printed.

Override detection with `--runtime native`,
`--runtime docker` or `--runtime apptainer`. This example supports
`--profile noble`, `resolute` and `trixie`. A native run must match the host.
Spack MPICH provides the core only. Open MPI 5 uses a separate layout.

The launcher asks before downloading an image and never installs APT packages.
If preparation is needed in a non-interactive shell, it prints the setup
commands and exits with status 2. A completed launch returns the solver status.

## Choose another example

Use `fpp list` to see the exact commands supported by this installation.
The default output follows the CFG under `./feelppdb`, with separate directories
for study variants that share inputs.
Add `--dry-run` to inspect the executable, configuration and destination first.

| Command | Example |
| --- | --- |
| `fpp run solid cantilever` | Bending of a clamped beam |
| `fpp run solid le1` | NAFEMS LE1 plate |
| `fpp run fluid cfd1` | Steady flow around a cylinder |
| `fpp run fluid cfd3-start` | First 0.1 s of transient flow with mesh adaptation |
| `fpp run cfpdes bratu` | Bratu equation on a square |
| `fpp run cfpdes advection-skew` | Skew advection |
| `fpp run heat thermo2d` | Transient heat transfer |
| `fpp run electric quarter-turn` | Potential in a quarter turn |
| `fpp run thermoelectric test` | Joule heating in two conductors |
| `fpp run heatfluid cavity` | Natural convection in a cavity |

The CFD3 example sets `--ts.time-final=0.1` for a short demonstration.
The installed CFG still specifies 10 s for the full benchmark. Use a separate
output directory for a full run. Both this example and thermo2d write a time
series. FSI, HDG, Maxwell and Multifluid require additional builds or
data outside the distribution catalog.

## Run Solid studies

Use `fpp list solid` to see the full list. For example, preview the 2D
pendulum and then run it in a fresh directory.

```bash
fpp run solid pendulum-2d --dry-run
fpp run solid pendulum-2d --output ./pendulum
```

In addition to the beam and LE1, the solver distribution supplies the
inputs for these studies.

| Command | Study |
| --- | --- |
| `fpp run solid le10` | NAFEMS LE10 |
| `fpp run solid csm1` | Turek–Hron CSM1 |
| `fpp run solid csm2` | Turek–Hron CSM2 |
| `fpp run solid csm3` | Turek–Hron CSM3 |
| `fpp run solid solenoid` | Solenoid |
| `fpp run solid torsion` | Torsion bar with load increments of 0.1 |

For the following studies, `fpp` downloads the public reference ZIP from
[Girder](https://girder.math.unistra.fr/) and checks its size and SHA-256.
It checks each selected input against the catalog and copies only those
files into `inputs/` under the output directory. This happens before Slurm
submission. The solver may still need network access for external meshes
in the ribs, sensor, spring, suspension and winch studies.

| Command | Study |
| --- | --- |
| `fpp run solid pendulum-2d` | 2D pendulum |
| `fpp run solid pendulum-3d-start` | 3D pendulum through 0.03 s |
| `fpp run solid ribs` | Ribbed disk |
| `fpp run solid sensor` | Strain gauge |
| `fpp run solid sheet-rounded` | T9 plate with a fillet |
| `fpp run solid sheet-sharp` | T9 plate with a sharp corner |
| `fpp run solid spring` | Spring |
| `fpp run solid suspension` | Suspension with P1 elements |
| `fpp run solid t-beam` | T-beam |
| `fpp run solid vierendeel` | Vierendeel truss |
| `fpp run solid winch` | Winch with P1 elements through 0.003 rad |

To reuse the exact inputs from a downloaded ZIP, point `--inputs` to the
directory containing the CFG and its sibling files. A preview skips the
download and checks local inputs if supplied. For example, after unpacking
the sharp T9 archive in the current directory, run

```bash
fpp run solid sheet-sharp --inputs ./inputs --dry-run
```

The two T9 commands select different geometries and write to separate
directories. Use `--verbose` to see the solver options during a run.

## Choose the solver release

The selection applies to one command. With no option the launcher keeps the
0.112.0 catalog. Pass `--release 0.112.1` or `--release v0.112.1` to use the
Noble profile for the electric and thermoelectric conductors. The option
works before or after `list`, `catalog`, `info`, `scan` and `run`.

```bash
fpp --release 0.112.1 info
fpp catalog --release 0.112.1
fpp --release 0.112.1 list thermoelectric --online
fpp --release 0.112.1 run thermoelectric quarterturn-constant --runtime apptainer --dry-run
fpp --release 0.112.0 list fluid --online
```

The [0.112.1 study catalog](https://feelpp.github.io/toolbox/toolboxes/latest/_attachments/fpp/v0.112.1/catalog.json)
adds the cooled sector and HL-31 windings. The launcher includes two
packaged commands for this release, `electric quarter-turn` and
`thermoelectric test`. Other toolboxes remain available through 0.112.0.
The profile sets the native package version, Docker digest and Apptainer
checksum. An explicit release requires matching packages for native runs.
Omit `--release` to opt into a separately loaded module with
`--runtime native` after checking its version.

For an offline preview from a Toolbox checkout, use the matching directory.

```bash
catalog=toolboxes/modules/ROOT/attachments/fpp/v0.112.1/catalog.json
fpp --release 0.112.1 run electric hl-31-h1 --catalog "$catalog" --runtime docker --dry-run
```

An external catalog with a different solver version is rejected. Keep the
selected release and local catalog path with the recorded command.

## Run a study from the Toolbox manual

Use the installed `fpp` command for both packaged examples and reviewed studies.
A new study for a supported driver can be added in
[feelpp/toolbox](https://github.com/feelpp/toolbox/tree/develop/toolboxes/modules/ROOT/attachments/fpp)
without updating this package.

```bash
fpp list fluid --online
fpp run fluid stokes-layer --dry-run
fpp run fluid stokes-layer
fpp run cfpdes predator-waves --output feelppdb/patterns
```

`fpp list` and `fpp catalog` remain offline and describe the packaged release.
A packaged command always wins. For another supported selector, `run` reads
the small, versioned [Toolbox catalog](https://feelpp.github.io/toolbox/toolboxes/latest/_attachments/fpp/v0.112.0/catalog.json)
over HTTPS, including for a dry run. The manual supplies the case files and
their SHA-256 digests. The launcher selects the solver, package names and
images from its installed release. A saved scan entry cannot add a command.

For an offline run, copy the release directory, including its model and case
subdirectories, from a trusted checkout of the manual. Keep the revision with
your results. From that checkout you can run

```bash
catalog=toolboxes/modules/ROOT/attachments/fpp/v0.112.0/catalog.json
fpp list cfpdes --catalog "$catalog"
fpp run cfpdes predator-pilot --catalog "$catalog" --dry-run
fpp run cfpdes predator-pilot --catalog "$catalog" --output feelppdb/early
```

Local previews verify the inputs. Online previews read only the catalog unless
you also supply `--inputs DIR` to check a local copy. For a real run the launcher
verifies the selected files before reserving the result directory and places
them in its `inputs/` subdirectory before launching or submitting to Slurm.
The solver sees the same inputs in a container under `/results/inputs`.
Use a fresh `--output` when variants share a CFG directory.
Only use trusted catalogs and inputs. The digests check consistency with that
catalog, whose publisher controls the simulation model and geometry.

## Find examples by toolbox

Start with `fpp list solid` to see which examples the launcher can run.
Use `fpp solid scan` (or `fpp scan solid`) to find more input files. From
inside a checkout it scans that repository. Elsewhere it looks under
`$FEELPP_DATADIR/testcases/toolboxes` (by default
`/usr/share/feelpp/data/testcases/toolboxes`).

To scan both public repositories without a checkout, use GitHub CLI
(`gh`, signed in to github.com). Only `--online` contacts GitHub. It reads
the file names and Git object IDs at two fixed commits. An incomplete
listing stops the scan before any selection is saved.

```bash
fpp list solid
fpp solid scan --online
fpp solid scan --online --add pendulum2D
fpp list solid --all
```

To work offline, pass the path to either checkout or both. You can also
point to the `toolboxes` directory in a checkout.

```bash
fpp scan solid --feelpp ./feelpp --toolbox ./toolbox
fpp scan solid --toolbox ./toolbox --add toolbox:pendulum2D/pendulum2D.cfg
fpp scan solid --toolbox ./toolbox --json
```

The scan reports one row per CFG. Several run variants may share a CFG.
A `catalog-path` lists each matching command, also available in the JSON
`commands` array. The match uses the repository and path. Local edits to a
scanned file do not change the inputs that the command selects. Use
`fpp run solid cantilever --dry-run` to check the options for the beam.
A `candidate` needs a model and runtime check. The Solid point force is a
`diagnostic` because the released driver ignores that load.

A scan is read-only unless you pass `--add`. Select the exact key shown
in the scan or a unique file name without `.cfg`. Selections are local
bookmarks. They appear with `list --all` and never change `fpp run` or
`fpp catalog`. Scanning does not run code, fetch meshes or submit jobs.

Each selection stores the source directory or commit, the CFG path and
an input fingerprint under `$XDG_DATA_HOME/feelpp/examples` (by default
`~/.local/share/feelpp/examples`). A later scan marks a selection
`changed` if a sibling CFG, JSON, GEO or MSH file changed. Use `--add`
again to refresh it. The fingerprint covers regular files in that
directory only. It excludes external meshes, linked files and nested
directories. The JSON output includes the local path when scanning a
checkout. Review it before sharing.

## Check the environment and use Slurm

`fpp info` checks for the native solver and case files, the Docker engine and
cached images, Apptainer and verified SIFs, and Slurm clients in the current
shell. It also reports whether `SLURM_JOB_ID` is set. These checks do not
submit a job, contact a registry or test access to compute nodes.

Run the check after loading any modules you need. For a native installation
outside `/usr`, put `feelpp_toolbox_solid` on `PATH` and check its version.
Use `--runtime native` without `--profile` to select this installation explicitly.
The launcher looks for installed CFGs below the same prefix in `share/feelpp/data`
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
and returns the submission status. The batch job uses `srun` on the compute
node to start the solver or Apptainer. Check the job output in the case directory
(`slurm-<job-id>.out` by default) for completion. Both modes request one task
on one node. Set `--partition`, `--account` or `--time` if required by the site.
Automatic selection under Slurm considers packaged native builds and Apptainer.
Docker is available for local runs only.

## Maintain the simulation catalog

For packaging and publication, see the
[launcher release guide](https://github.com/feelpp/feelpp/blob/develop/ops/cli/RELEASING.md).
The launcher version is independent of the solver catalogs below.

`fpp catalog` exports the JSON file shipped in `feelpp.simulate` for the manuals.
For a new release, check the selected targets in `.github/plan-ci.json`, the
published package versions, the OCI manifest digests and the SIF layer digests.
Copy the global CFG `directory` into each example and run the catalog test.
Keep post-release images tied to their own commits.

Register each bundled JSON file in `RELEASES` and the wheel package data.
Keep `release.json` as the default until its replacement has equivalent
coverage. The online scan uses the solver commit in the selected file and the
[manual snapshot](https://github.com/feelpp/toolbox/commit/d63ee06fe24ce720903b77b01998411afc43d284)
in `_discovery.py`. Check the scan against local checkouts of both commits
when updating either pin. Only enable an example for a profile after
checking its executable and case files there.
