from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import sys
import uuid

DEFAULT_SPACK_TARGET = "spack:openmpi5"
SPACK_TARGET_ALIASES = {
    "spack": DEFAULT_SPACK_TARGET,
    "openmpi": "spack:openmpi",
    "spack-openmpi": "spack:openmpi",
    "openmpi5": "spack:openmpi5",
    "spack-openmpi5": "spack:openmpi5",
    "mpich": "spack:mpich",
    "spack-mpich": "spack:mpich",
}
VALID_SPACK_ONLY_JOBS = {"feelpp-full"}
INLINE_DIRECTIVE_KEYS = ("targets", "only", "skip", "mode")
INLINE_DIRECTIVE_RE = re.compile(
    rf"(?:(?<=^)|(?<=[,\s]))({'|'.join(INLINE_DIRECTIVE_KEYS)})\s*=",
    re.IGNORECASE,
)


class PlannerDirectiveError(ValueError):
    """Raised when workflow_dispatch inputs cannot be mapped safely."""


def _split_tokens(raw: str) -> list[str]:
    return [token for token in re.split(r"[\s,]+", raw.strip()) if token]


def _normalize_token_list(raw: str, *, aliases: dict[str, str] | None = None) -> list[str]:
    seen: set[str] = set()
    normalized: list[str] = []
    for token in _split_tokens(raw):
        lower_token = token.lower()
        value = aliases.get(lower_token, lower_token) if aliases else lower_token
        if value in seen:
            continue
        seen.add(value)
        normalized.append(value)
    return normalized


def normalize_targets(raw_targets: str) -> list[str]:
    """Expand CI dispatch aliases and keep the first occurrence of each target.

    The ``spack`` shortcut selects OpenMPI 5. Explicit ``openmpi`` and
    ``spack-openmpi`` requests keep selecting OpenMPI 4.
    """
    return _normalize_token_list(raw_targets, aliases=SPACK_TARGET_ALIASES)


def _is_spack_target(target: str) -> bool:
    return target.startswith("spack:")


def normalize_list_value(raw: str) -> str:
    return ",".join(_normalize_token_list(raw))


def _extract_embedded_directives(raw_targets: str) -> tuple[str, dict[str, list[str]]]:
    directives: dict[str, list[str]] = {key: [] for key in INLINE_DIRECTIVE_KEYS}
    target_fragments: list[str] = []
    matches = list(INLINE_DIRECTIVE_RE.finditer(raw_targets))

    if not matches:
        return raw_targets, directives

    cursor = 0
    for index, match in enumerate(matches):
        prefix = raw_targets[cursor : match.start()].strip(" ,")
        if prefix:
            target_fragments.append(prefix)

        key = match.group(1).lower()
        value_start = match.end()
        value_end = matches[index + 1].start() if index + 1 < len(matches) else len(raw_targets)
        value = raw_targets[value_start:value_end].strip(" ,")
        if value:
            directives[key].append(value)
        cursor = value_end

    suffix = raw_targets[cursor:].strip(" ,")
    if suffix:
        target_fragments.append(suffix)

    if directives["targets"]:
        target_fragments.extend(directives["targets"])
        directives["targets"] = []

    return ",".join(target_fragments), directives


def build_planner_message(
    *,
    targets: str = "",
    only: str = "",
    skip: str = "",
    mode: str = "",
    spack_components: bool = False,
) -> str:
    """Translate dispatch inputs into newline-separated CI planner directives.

    OpenMPI 5 alone selects a full build by default. Set ``spack_components``
    to request component jobs. Unsupported Spack filters and modes raise
    ``PlannerDirectiveError``.
    """
    lines: list[str] = []
    targets, embedded_directives = _extract_embedded_directives(targets)
    normalized_targets = normalize_targets(targets)
    normalized_only = normalize_list_value(" ".join([only, *embedded_directives["only"]]))
    normalized_skip = normalize_list_value(" ".join([skip, *embedded_directives["skip"]]))
    raw_mode = mode.strip() or " ".join(embedded_directives["mode"]).strip()
    normalized_mode = raw_mode.lower()
    restricted_spack_targets = [
        target for target in normalized_targets
        if _is_spack_target(target) and not (spack_components and target in {"spack:openmpi5", "spack:mpich"})
    ]
    spack_only = bool(normalized_targets) and all(
        _is_spack_target(target) for target in normalized_targets
    )

    if "spack:mpich" in normalized_targets:
        if not spack_components:
            raise PlannerDirectiveError("spack:mpich requires spack_components=true")
        if normalized_mode == "full":
            raise PlannerDirectiveError("spack:mpich supports only mode=components")
        if normalized_only and not {"feelpp"}.issuperset(_split_tokens(normalized_only)):
            raise PlannerDirectiveError("spack:mpich supports only the feelpp component")
        if any(
            _is_spack_target(target) and target not in {"spack:mpich", "spack:openmpi5"}
            for target in normalized_targets
        ):
            raise PlannerDirectiveError("spack:mpich cannot be combined with full-only Spack targets")

    if normalized_targets:
        lines.append(f"targets={','.join(normalized_targets)}")

    if restricted_spack_targets:
        invalid_only = [
            token
            for token in _split_tokens(normalized_only)
            if ":" not in token and token not in VALID_SPACK_ONLY_JOBS
        ]
        if invalid_only:
            invalid_values = ", ".join(invalid_only)
            raise PlannerDirectiveError(
                "Spack targets only support the feelpp-full job; "
                f"invalid only= value(s): {invalid_values}"
            )

        if normalized_skip:
            raise PlannerDirectiveError(
                "Spack targets do not support skip= filters; "
                "use mode=full without component job filters"
            )

        if spack_only and normalized_mode and normalized_mode != "full":
            raise PlannerDirectiveError("Spack targets are only supported with mode=full")

        if spack_only and not normalized_mode:
            normalized_mode = "full"

    if spack_components and {"spack:openmpi5", "spack:mpich"}.intersection(normalized_targets) and not normalized_mode:
        normalized_mode = "components"

    if normalized_only:
        lines.append(f"only={normalized_only}")
    if normalized_skip:
        lines.append(f"skip={normalized_skip}")
    if normalized_mode:
        lines.append(f"mode={normalized_mode}")

    return "\n".join(lines)


def write_github_output(*, output_path: str, output_name: str, value: str) -> None:
    delimiter = f"FEELPP_OUTPUT_{uuid.uuid4().hex}"
    output_file = Path(output_path)
    with output_file.open("a", encoding="utf-8") as handle:
        handle.write(f"{output_name}<<{delimiter}\n")
        if value:
            handle.write(value)
        handle.write("\n")
        handle.write(f"{delimiter}\n")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="python -m feelpp.ops.ci.planner_directives")
    parser.add_argument("--targets", default=None, help="Raw workflow_dispatch targets input")
    parser.add_argument("--only", default=None, help="Raw workflow_dispatch only input")
    parser.add_argument("--skip", default=None, help="Raw workflow_dispatch skip input")
    parser.add_argument("--mode", default=None, help="Raw workflow_dispatch mode input")
    parser.add_argument("--spack-components", action="store_true", help="Allow OpenMPI 5 and MPICH core component jobs")
    parser.add_argument(
        "--github-output",
        default=None,
        help="Path to the GitHub Actions output file. Defaults to $GITHUB_OUTPUT.",
    )
    parser.add_argument(
        "--output-name",
        default="message",
        help="GitHub Actions output variable name to write.",
    )
    return parser


def _resolve_input(value: str | None, env_name: str) -> str:
    if value is not None:
        return value
    return os.environ.get(env_name, "")


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    try:
        message = build_planner_message(
            targets=_resolve_input(args.targets, "RAW_TARGETS"),
            only=_resolve_input(args.only, "RAW_ONLY"),
            skip=_resolve_input(args.skip, "RAW_SKIP"),
            mode=_resolve_input(args.mode, "RAW_MODE"),
            spack_components=args.spack_components or os.environ.get("RAW_SPACK_COMPONENTS", "").lower() == "true",
        )
    except PlannerDirectiveError as exc:
        print(str(exc), file=sys.stderr)
        return 1

    output_path = args.github_output or os.environ.get("GITHUB_OUTPUT", "")
    if output_path:
        write_github_output(output_path=output_path, output_name=args.output_name, value=message)
    elif message:
        print(message)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
