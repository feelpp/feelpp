<!--
SPDX-FileContributor: Christophe Prud'homme <christophe.prudhomme@feelpp.org>
SPDX-FileCopyrightText: 2026 University of Strasbourg
SPDX-License-Identifier: LGPL-3.0-or-later
-->

# Release the standalone fpp launcher

The **Package feelpp-cli** workflow builds the `feelpp-cli` Python distribution
from `ops/cli`. It installs the `fpp` executable. The version in
`ops/cli/pyproject.toml` belongs to the launcher. The value in
`fpp --release 0.112.1` selects a solver catalog.

## Check a candidate

Update the launcher version and run `uv lock --project ops/cli` before
releasing a new version. Submit the changes for review. Pull requests
and pushes to `develop` that affect the launcher run the packaging checks.
A solver tag or GitHub release does not publish this package.

For a manual check, run **Package feelpp-cli** from `develop` with
`publish_version` empty. The equivalent command is

```sh
gh workflow run pkg-feelpp-cli.yml --repo feelpp/feelpp --ref develop
```

The build produces one source archive and one universal wheel. Both go
through strict Twine checks. The installation jobs use the same artifact
ID and check each file in its own clean environment on Python 3.11, 3.12
and 3.15. They run the installed command outside the checkout, compare
the default and explicit catalogs and preview two runs without a solver.

## Configure publication once

1. Create a GitHub environment named `pypi-feelpp-cli` in `feelpp/feelpp`.
   Restrict deployments to the `develop` branch and add required reviewers.
   A publication request fails before deployment if the environment or its
   reviewer rule is missing.
2. Select the intended owner on PyPI. For the first release, configure a
   [pending Trusted Publisher](https://docs.pypi.org/trusted-publishers/creating-a-project-through-oidc/).
   For an existing project, check its publisher settings.

| PyPI setting | Value |
| --- | --- |
| Project | `feelpp-cli` |
| GitHub owner | `feelpp` |
| Repository | `feelpp` |
| Workflow filename | `pkg-feelpp-cli.yml` |
| Environment | `pypi-feelpp-cli` |

Only the publication job can request an OIDC token. It downloads the
tested artifact without checking out the repository or rebuilding the
package. No stored PyPI token is needed.

## Publish an approved version

1. Start a manual run on `develop`. Enter the exact launcher version
   without a leading `v` in `publish_version`. This requests a public upload.
2. Before approving the deployment, check the run commit, both filenames
   and SHA-256 values in the build summary and all installation results.
   Use the files from the pending run for review. A separate build can
   have different hashes.
3. After approval, the workflow uploads those files to PyPI and compares
   both names and SHA-256 values with the public version record. Confirm
   the project owner and try the published launcher in a fresh directory
   with `uvx --from "feelpp-cli==$VERSION" fpp list`, setting `VERSION` to
   the approved launcher version.

If publication fails, inspect the PyPI version record before retrying.
A partial upload can leave one filename in use. Preserve the tested files
and their hashes. Never attempt to replace an existing file.
