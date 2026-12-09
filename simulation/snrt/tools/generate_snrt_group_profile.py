#!/usr/bin/env python3
"""Generate matching Fortran and C constants for a versioned SNRT group set."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
from pathlib import Path


PROFILE_ID = re.compile(r"^[a-z][a-z0-9_]{2,63}$")
SHA256 = re.compile(r"^[0-9a-f]{64}$")
GIT_COMMIT = re.compile(r"^[0-9a-f]{40}$")


def _unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def load_json(text_or_bytes):
    return json.loads(text_or_bytes, object_pairs_hook=_unique_object)


def read_profile(manifest_path: Path, profile_id: str) -> tuple[int, list[float], str]:
    manifest_path = manifest_path.resolve(strict=True)
    manifest = load_json(manifest_path.read_text())
    if manifest.get("schema") != "snrt_group_profiles_v1":
        raise ValueError("unsupported group-profile manifest schema")
    if not PROFILE_ID.fullmatch(profile_id):
        raise ValueError("invalid profile identifier")
    try:
        profile = manifest["profiles"][profile_id]
    except KeyError as exc:
        raise ValueError(f"unknown group profile: {profile_id}") from exc
    edge_path = (manifest_path.parent / profile["edge_file"]).resolve(strict=True)
    if edge_path.parent != manifest_path.parent:
        raise ValueError("group edge file must be beside the profile manifest")
    raw = edge_path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != profile.get("edges_sha256"):
        raise ValueError("edge-file SHA256 does not match the manifest")
    edges = [float(line.split("#", 1)[0].strip()) for line in raw.decode().splitlines()
             if line.split("#", 1)[0].strip()]
    n = profile.get("group_count")
    if not isinstance(n, int) or n < 1 or len(edges) != n + 1:
        raise ValueError("edge count does not match the declared group count")
    if not all(math.isfinite(x) and x > 0 for x in edges):
        raise ValueError("group edges must be finite and positive")
    if any(b <= a for a, b in zip(edges, edges[1:])):
        raise ValueError("group edges must be strictly increasing")
    return n, edges, digest


def read_source_binding(manifest_path: Path, profile_id: str, edges_digest: str) -> dict[str, object] | None:
    manifest_path = manifest_path.resolve(strict=True)
    profile = load_json(manifest_path.read_text())["profiles"][profile_id]
    spec = profile.get("source_boundary_contract")
    if spec is None:
        return None
    if not isinstance(spec, dict) or not isinstance(spec.get("file"), str):
        raise ValueError("source_boundary_contract must name a JSON file")
    snrt_root = manifest_path.parent.parent.resolve(strict=True)
    contract_path = (manifest_path.parent / spec["file"]).resolve(strict=True)
    try:
        contract_path.relative_to(snrt_root)
    except ValueError as exc:
        raise ValueError("source boundary contract must remain inside simulation/snrt") from exc
    raw = contract_path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if not SHA256.fullmatch(spec.get("sha256", "")) or digest != spec["sha256"]:
        raise ValueError("source-boundary contract SHA256 does not match the profile registry")
    contract = load_json(raw)
    if contract.get("schema") != "snrt_agn_source_boundary_contract_v1":
        raise ValueError("unsupported source-boundary contract schema")
    if contract.get("runtime_enforced") is not True:
        raise ValueError("profile source-boundary contract is not marked runtime-enforced")
    if (contract.get("profile_id") != profile_id or
            contract.get("group_set_id") != profile_id or
            contract.get("group_edges_sha256") != edges_digest):
        raise ValueError("source-boundary contract does not match compiled group identity")
    boundary = contract.get("resolved_boundary_assumption", {})
    if boundary.get("f_escape") != 1.0:
        raise ValueError("this runtime source path currently supports only the declared f_escape=1 boundary")
    source = contract.get("source", {})
    identity = contract.get("runtime_contract_identity", {})
    ledger_rel = source.get("moments_ledger_path", "")
    if not isinstance(ledger_rel, str) or not ledger_rel:
        raise ValueError("source-boundary contract does not identify its moments ledger")
    ledger_path = (snrt_root / ledger_rel).resolve(strict=True)
    try:
        ledger_path.relative_to(snrt_root)
    except ValueError as exc:
        raise ValueError("source moments ledger must remain inside simulation/snrt") from exc
    ledger_raw = ledger_path.read_bytes()
    ledger_digest = hashlib.sha256(ledger_raw).hexdigest()
    if ledger_digest != source.get("moments_ledger_sha256"):
        raise ValueError("source moments ledger SHA256 does not match the source-boundary contract")
    ledger = load_json(ledger_raw)
    if ledger.get("profile_id") != profile_id or ledger.get("group_edges_sha256") != edges_digest:
        raise ValueError("source moments ledger does not match the compiled group identity")
    ledger_source = ledger.get("source_model", {})
    for key, value in ledger_source.items():
        if source.get(key) != value:
            raise ValueError(f"source declaration disagrees with its moments ledger field: {key}")
    fixed_source = {
        "name": "Su et al. agnSED",
        "pinned_commit": "200dbbf4e606bbf4a7d6d72c7883951940c8f57a",
        "log10_black_hole_mass_msun": 8.0,
        "log10_eddington_scaled_accretion_rate": -1.0,
        "branch": "disk-corona",
        "spin": 0.0,
        "spectrum": "intrinsic; no unresolved obscuration",
    }
    if any(source.get(key) != value for key, value in fixed_source.items()):
        raise ValueError("this restricted profile only binds the fixed unobscured M8/mdot=-1 template")
    if not contract.get("contract_id", "").endswith("_fesc1"):
        raise ValueError("f_escape=1 must be represented in the fixed source-contract identity")
    expected = {
        "source_id": contract.get("contract_id", ""),
        "source_sha256": source.get("moments_ledger_sha256", ""),
        "source_commit_binding": source.get("pinned_commit", ""),
        "approval_id": identity.get("approval_id", ""),
        "contract_status": contract.get("status", ""),
        "fraction_semantics": identity.get("fraction_semantics", ""),
    }
    if any(not isinstance(value, str) or not value for value in expected.values()):
        raise ValueError("source-boundary contract runtime identity is incomplete")
    if identity.get("source_id") != expected["source_id"] or \
            identity.get("source_sha256") != expected["source_sha256"] or \
            identity.get("source_commit_binding") != expected["source_commit_binding"] or \
            identity.get("contract_status") != expected["contract_status"]:
        raise ValueError("source-boundary runtime identity disagrees with its source declaration")
    if not SHA256.fullmatch(expected["source_sha256"]):
        raise ValueError("source moments ledger SHA256 is malformed")
    if not GIT_COMMIT.fullmatch(expected["source_commit_binding"]):
        raise ValueError("pinned source commit is malformed")
    if expected["fraction_semantics"] != "escaped":
        raise ValueError("resolved-domain source contracts must use escaped fraction semantics")
    if any(len(value) > 128 or any(ch in value for ch in "'\"\\\n\r")
           for value in expected.values()):
        raise ValueError("source-boundary identity contains an unsafe or overlong value")
    if profile.get("runtime_admissible") is True and contract.get("status") != "approved_production":
        raise ValueError("runtime-admissible group profile requires an approved production source contract")
    means = [g.get("photon_weighted_mean_energy_ev") for g in ledger.get("groups", [])]
    fractions = [g.get("energy_fraction_of_L_grid") for g in ledger.get("groups", [])]
    if len(means) != profile.get("group_count") or len(fractions) != profile.get("group_count"):
        raise ValueError("source moments ledger group arrays do not match the compiled profile")
    if any(not isinstance(x, (int, float)) or not math.isfinite(x) or x <= 0 for x in means):
        raise ValueError("source moments ledger has invalid photon-weighted group means")
    if any(not isinstance(x, (int, float)) or not math.isfinite(x) or x < 0 for x in fractions):
        raise ValueError("source moments ledger has invalid group energy fractions")
    represented = sum(fractions)
    represented_total = ledger.get("represented_energy_fraction_of_L_grid")
    if (not isinstance(represented_total, (int, float)) or
            not math.isfinite(represented_total) or represented_total < 0 or represented_total > 1):
        raise ValueError("source moments ledger has an invalid represented-energy total")
    if abs(represented - represented_total) > 1e-12:
        raise ValueError("source moment fractions do not close to the ledger represented fraction")
    expected["mean_energy_ev"] = [float(x) for x in means]
    expected["energy_fraction"] = [float(x) for x in fractions]
    return expected


def fortran_include(profile_id: str, n: int, edges: list[float], digest: str,
                    runtime_admissible: bool,
                    source_binding: dict[str, object] | None = None,
                    chimes_atomic_bank_sha256: str = "",
                    chimes_molecular_bank_sha256: str = "") -> str:
    values = ", &\n       ".join(f"{x:.17g}d0" for x in edges)
    binding = source_binding or {}
    required = source_binding is not None
    expected_means = binding.get("mean_energy_ev", [0.0] * n)
    expected_fractions = binding.get("energy_fraction", [0.0] * n)
    if len(expected_means) != n or len(expected_fractions) != n:
        raise ValueError("source N/E moments do not match the generated group count")
    mean_values = ", &\n       ".join(f"{float(x):.17g}d0" for x in expected_means)
    fraction_values = ", &\n       ".join(f"{float(x):.17g}d0" for x in expected_fractions)
    for key in ("source_id", "source_sha256", "source_commit_binding", "approval_id",
                "contract_status", "fraction_semantics"):
        if "'" in binding.get(key, "") or "\n" in binding.get(key, ""):
            raise ValueError(f"invalid source binding value for {key}")
    return (
        "! Generated by generate_snrt_group_profile.py; do not edit.\n"
        f"  integer, parameter, public :: snrt_ngroups = {n}\n"
        "  integer, parameter, public :: snrt_nedges = snrt_ngroups + 1\n"
        "  real(dp), parameter, public :: snrt_group_edges_ev(snrt_nedges) = (/ &\n"
        f"       {values} /)\n"
        f"  character(len=*), parameter, public :: snrt_group_set_id = '{profile_id}'\n"
        f"  character(len=*), parameter, public :: snrt_group_edges_sha256 = '{digest}'\n"
        f"  character(len=*), parameter, public :: snrt_group_chimes_atomic_bank_sha256 = '{chimes_atomic_bank_sha256}'\n"
        f"  character(len=*), parameter, public :: snrt_group_chimes_molecular_bank_sha256 = '{chimes_molecular_bank_sha256}'\n"
        f"  logical, parameter, public :: snrt_group_source_binding_required = "
        f"{'.true.' if required else '.false.'}\n"
        f"  character(len=*), parameter, public :: snrt_group_expected_source_id = '{binding.get('source_id', '')}'\n"
        f"  character(len=*), parameter, public :: snrt_group_expected_source_sha256 = '{binding.get('source_sha256', '')}'\n"
        f"  character(len=*), parameter, public :: snrt_group_expected_source_commit_binding = '{binding.get('source_commit_binding', '')}'\n"
        f"  character(len=*), parameter, public :: snrt_group_expected_source_approval_id = '{binding.get('approval_id', '')}'\n"
        f"  character(len=*), parameter, public :: snrt_group_expected_source_status = '{binding.get('contract_status', '')}'\n"
        f"  character(len=*), parameter, public :: snrt_group_expected_fraction_semantics = '{binding.get('fraction_semantics', '')}'\n"
        "  real(dp), parameter, public :: snrt_group_expected_mean_energy_ev(snrt_ngroups) = (/ &\n"
        f"       {mean_values} /)\n"
        "  real(dp), parameter, public :: snrt_group_expected_energy_fraction(snrt_ngroups) = (/ &\n"
        f"       {fraction_values} /)\n"
        f"  logical, parameter, public :: snrt_group_profile_runtime_admissible = "
        f"{'.true.' if runtime_admissible else '.false.'}\n"
    )


def c_header(profile_id: str, n: int, edges: list[float], digest: str,
             runtime_admissible: bool,
             source_binding: dict[str, object] | None = None,
             chimes_atomic_bank_sha256: str = "",
             chimes_molecular_bank_sha256: str = "") -> str:
    values = ",\n    ".join(f"{x:.17g}" for x in edges)
    binding = source_binding or {}
    expected_means = binding.get("mean_energy_ev", [0.0] * n)
    expected_fractions = binding.get("energy_fraction", [0.0] * n)
    if len(expected_means) != n or len(expected_fractions) != n:
        raise ValueError("source N/E moments do not match the generated group count")
    mean_values = ",\n    ".join(f"{float(x):.17g}" for x in expected_means)
    fraction_values = ",\n    ".join(f"{float(x):.17g}" for x in expected_fractions)
    return (
        "/* Generated by generate_snrt_group_profile.py; do not edit. */\n"
        "#ifndef SNRT_GROUP_PROFILE_GENERATED_H\n"
        "#define SNRT_GROUP_PROFILE_GENERATED_H\n"
        f"#define SNRT_GROUP_COUNT {n}\n"
        f'#define SNRT_GROUP_SET_ID "{profile_id}"\n'
        f'#define SNRT_GROUP_EDGES_SHA256 "{digest}"\n'
        f'#define SNRT_GROUP_CHIMES_ATOMIC_BANK_SHA256 "{chimes_atomic_bank_sha256}"\n'
        f'#define SNRT_GROUP_CHIMES_MOLECULAR_BANK_SHA256 "{chimes_molecular_bank_sha256}"\n'
        f"#define SNRT_GROUP_SOURCE_BINDING_REQUIRED {int(source_binding is not None)}\n"
        f'#define SNRT_GROUP_EXPECTED_SOURCE_ID "{binding.get("source_id", "")}"\n'
        f'#define SNRT_GROUP_EXPECTED_SOURCE_SHA256 "{binding.get("source_sha256", "")}"\n'
        f'#define SNRT_GROUP_EXPECTED_SOURCE_COMMIT "{binding.get("source_commit_binding", "")}"\n'
        f'#define SNRT_GROUP_EXPECTED_SOURCE_APPROVAL_ID "{binding.get("approval_id", "")}"\n'
        f'#define SNRT_GROUP_EXPECTED_SOURCE_STATUS "{binding.get("contract_status", "")}"\n'
        f'#define SNRT_GROUP_EXPECTED_FRACTION_SEMANTICS "{binding.get("fraction_semantics", "")}"\n'
        f"static const double snrt_group_expected_mean_energy_ev[SNRT_GROUP_COUNT] = {{\n    {mean_values}\n}};\n"
        f"static const double snrt_group_expected_energy_fraction[SNRT_GROUP_COUNT] = {{\n    {fraction_values}\n}};\n"
        f"#define SNRT_GROUP_PROFILE_RUNTIME_ADMISSIBLE {int(runtime_admissible)}\n"
        f"static const double snrt_profile_group_edges[SNRT_GROUP_COUNT + 1] = {{\n    {values}\n}};\n"
        "#endif\n"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--profile", required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    n, edges, digest = read_profile(args.manifest, args.profile)
    manifest = load_json(args.manifest.read_text())
    profile = manifest['profiles'][args.profile]
    chimes_atomic_bank_sha256 = profile.get('chimes_atomic_bank_sha256', '')
    if not SHA256.fullmatch(chimes_atomic_bank_sha256):
        raise ValueError("profile must bind a valid CHIMES atomic-bank SHA256")
    chimes_molecular_bank_sha256 = profile.get('chimes_molecular_bank_sha256', '')
    if not SHA256.fullmatch(chimes_molecular_bank_sha256):
        raise ValueError("profile must bind a valid CHIMES molecular-bank SHA256")
    runtime_admissible = profile.get('runtime_admissible') is True
    source_binding = read_source_binding(args.manifest, args.profile, digest)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    (args.output_dir / "snrt_group_profile_f90.inc").write_text(
        fortran_include(args.profile, n, edges, digest, runtime_admissible, source_binding,
                        chimes_atomic_bank_sha256, chimes_molecular_bank_sha256)
    )
    (args.output_dir / "snrt_group_profile.h").write_text(
        c_header(args.profile, n, edges, digest, runtime_admissible, source_binding,
                 chimes_atomic_bank_sha256, chimes_molecular_bank_sha256)
    )
    print(f"SNRT_GROUP_PROFILE id={args.profile} ngroups={n} runtime_admissible={runtime_admissible} source_binding={source_binding is not None} edges_sha256={digest}")


if __name__ == "__main__":
    main()
