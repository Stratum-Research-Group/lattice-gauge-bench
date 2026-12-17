#!/usr/bin/env python3
"""
CI Hash-Lock & Schema Gate for Pre-Registered SU(2) Sector (`configs/su2.json`):
1. Verifies `configs/su2.json` SHA-256 matches `configs/su2.json.sha256` before any `runs/su2_*.json` lands,
   and that every `runs/su2_*.json` embeds the exact matching `su2_config_sha256`.
2. Verifies uniform 3.0 sigma multiplier across `configs/su2.json` and forbids waiver/skip flags.
3. Validates `runs/su2_gateNN.json` schema (explicit `sigma_multiple`, literal thresholds, `tau_int`,
   no waiver/skip fields) on both live artifacts (if any exist) and negative-control fixtures.
"""
import hashlib
import json
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SU2_JSON = ROOT / "configs" / "su2.json"
SU2_SHA_FILE = ROOT / "configs" / "su2.json.sha256"

FORBIDDEN_KEYS = {"waiver", "waived", "skip", "skipped", "override_pass", "ignore_failure"}
REQUIRED_ARTIFACT_KEYS = {
    "gate",
    "group",
    "git_commit",
    "su2_config_sha256",
    "beta",
    "volumes",
    "sweeps",
    "tau_int",
    "measurements",
    "thresholds_copied",
    "checks",
    "status",
    "failed_criteria",
}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate_su2_config(cfg: dict):
    assert cfg.get("group") == "SU(2)", "group must be explicitly 'SU(2)'"
    assert cfg.get("uniform_sigma_multiplier") == 3.0, "uniform_sigma_multiplier must be 3.0"
    assert cfg.get("continuum_fit_betas") == [2.509, 2.6, 2.7], "2.427 must be excluded from continuum_fit_betas"
    assert cfg.get("excluded_validation_beta") == 2.427, "2.427 must be marked excluded_validation_beta"

    # Walk entire tree for forbidden waiver keys or non-3.0 sigma gate multipliers (except 1.0 plateau slice flatness)
    def walk(node, path=""):
        if isinstance(node, dict):
            for k, v in node.items():
                assert k.lower() not in FORBIDDEN_KEYS, f"Forbidden waiver/skip key in su2.json: {path}.{k}"
                if (k.endswith("_min_sigma") or k.endswith("_max_sigma")) and k != "meff_plateau_max_sigma":
                    assert float(v) == 3.0, f"Non-uniform sigma multiplier at {path}.{k}: {v} != 3.0"
                walk(v, f"{path}.{k}")
        elif isinstance(node, list):
            for idx, item in enumerate(node):
                walk(item, f"{path}[{idx}]")

    walk(cfg)


def validate_su2_gate_artifact(artifact_path: Path, expected_sha256: str):
    doc = json.loads(artifact_path.read_text())
    missing = REQUIRED_ARTIFACT_KEYS - set(doc.keys())
    if missing:
        raise ValueError(f"{artifact_path}: missing required keys {sorted(missing)}")

    # Legacy artifacts committed before 54913dd (edb0bf5 for gate03-05, 75065f5 for gate06)
    # predate git_dirty and binary_sha256; all newer artifacts must include them.
    commit = str(doc.get("git_commit", ""))
    is_legacy = (
        (artifact_path.name in {"su2_gate03.json", "su2_gate04.json", "su2_gate05.json"} and commit.startswith("edb0bf5"))
        or (artifact_path.name == "su2_gate06.json" and commit.startswith("75065f5"))
    )
    if not is_legacy:
        if "git_dirty" not in doc or not isinstance(doc["git_dirty"], bool):
            raise ValueError(f"{artifact_path}: missing or non-bool 'git_dirty'")
        bhash = doc.get("binary_sha256", "")
        if not isinstance(bhash, str) or len(bhash) != 64 or not all(c in "0123456789abcdefABCDEF" for c in bhash):
            raise ValueError(f"{artifact_path}: missing or invalid 'binary_sha256'")

    def check_forbidden(node, path=""):
        if isinstance(node, dict):
            for k, v in node.items():
                if k.lower() in FORBIDDEN_KEYS:
                    raise ValueError(f"{artifact_path}: forbidden waiver/skip key '{path}.{k}'")
                check_forbidden(v, f"{path}.{k}")
        elif isinstance(node, list):
            for i, x in enumerate(node):
                check_forbidden(x, f"{path}[{i}]")

    check_forbidden(doc)

    if doc["group"] != "SU(2)":
        raise ValueError(f"{artifact_path}: group must be 'SU(2)', got {doc['group']!r}")
    if doc["su2_config_sha256"] != expected_sha256:
        raise ValueError(
            f"{artifact_path}: configs/su2.json hash mismatch! artifact={doc['su2_config_sha256']} != current={expected_sha256}"
        )
    if not isinstance(doc["tau_int"], dict) or not doc["tau_int"]:
        raise ValueError(f"{artifact_path}: tau_int must be a non-empty dict of measured autocorrelation times")
    for k, tv in doc["tau_int"].items():
        if tv is None or float(tv) <= 0.0:
            raise ValueError(f"{artifact_path}: invalid or unmeasured tau_int[{k}]={tv}")
    if not isinstance(doc["thresholds_copied"], dict) or not doc["thresholds_copied"]:
        raise ValueError(f"{artifact_path}: thresholds_copied must be non-empty literal numbers")
    if not isinstance(doc["checks"], list) or not doc["checks"]:
        raise ValueError(f"{artifact_path}: checks list must be non-empty")
    for chk in doc["checks"]:
        for req in ("name", "value", "sigma", "sigma_multiple", "limit_sigma", "pass"):
            if req not in chk:
                raise ValueError(f"{artifact_path}: check missing '{req}': {chk}")
        if chk["sigma_multiple"] is None or chk["sigma"] is None or float(chk["sigma"]) <= 0.0:
            raise ValueError(f"{artifact_path}: check '{chk['name']}' has invalid sigma or omitted sigma_multiple")
    if doc["status"] not in ("PASS", "STOP", "VOID"):
        raise ValueError(f"{artifact_path}: invalid status {doc['status']!r}")
    if doc["status"] != "PASS" and not doc["failed_criteria"]:
        raise ValueError(f"{artifact_path}: non-PASS gate must name failed_criteria")


def test_negative_controls(expected_sha: str):
    base = {
        "gate": "gate03",
        "group": "SU(2)",
        "git_commit": "deadbeef",
        "git_dirty": False,
        "binary_sha256": "0" * 64,
        "su2_config_sha256": expected_sha,
        "beta": 2.427,
        "volumes": [[16, 20, 20, 20]],
        "sweeps": 2000,
        "tau_int": {"plaquette": 1.4, "polyakov": 3.2},
        "measurements": {"plaquette": {"value": 0.63643, "se": 2e-5, "rel_se": 3.1e-5}},
        "thresholds_copied": {"plaquette_max_sigma": 3.0},
        "checks": [
            {"name": "plaquette_anchor", "value": 7e-7, "sigma": 2.05e-5, "sigma_multiple": 0.034, "limit_sigma": 3.0, "pass": True}
        ],
        "status": "PASS",
        "failed_criteria": [],
    }
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "su2_gate03.json"
        p.write_text(json.dumps(base))
        validate_su2_gate_artifact(p, expected_sha)

        # 1. Tampered config hash must fail
        bad_hash = dict(base, su2_config_sha256="0" * 64)
        p.write_text(json.dumps(bad_hash))
        try:
            validate_su2_gate_artifact(p, expected_sha)
            raise AssertionError("Tampered su2_config_sha256 did not fail!")
        except ValueError:
            pass

        # 2. Omitted sigma_multiple must fail
        bad_sig = dict(base, checks=[{"name": "c", "value": 0.1, "sigma": 0.05, "limit_sigma": 3.0, "pass": True}])
        p.write_text(json.dumps(bad_sig))
        try:
            validate_su2_gate_artifact(p, expected_sha)
            raise AssertionError("Omitted sigma_multiple did not fail!")
        except ValueError:
            pass

        # 3. Waiver flag must fail
        bad_waiver = dict(base, waiver="excused")
        p.write_text(json.dumps(bad_waiver))
        try:
            validate_su2_gate_artifact(p, expected_sha)
            raise AssertionError("Waiver key did not fail!")
        except ValueError:
            pass


def main():
    assert SU2_JSON.exists(), f"Missing {SU2_JSON}"
    assert SU2_SHA_FILE.exists(), f"Missing {SU2_SHA_FILE}"
    actual_sha = sha256_file(SU2_JSON)
    pinned_sha = SU2_SHA_FILE.read_text().strip().split()[0]
    assert actual_sha == pinned_sha, (
        f"configs/su2.json SHA-256 ({actual_sha}) does not match pinned lock ({pinned_sha})!"
    )

    cfg = json.loads(SU2_JSON.read_text())
    validate_su2_config(cfg)
    test_negative_controls(actual_sha)

    live_su2_runs = sorted((ROOT / "runs").glob("su2_*.json"))
    for rp in live_su2_runs:
        validate_su2_gate_artifact(rp, actual_sha)

    print(f"su2_prereg_lock: PASS (sha256={actual_sha[:16]}..., live_artifacts={len(live_su2_runs)}, 0 waivers)")


if __name__ == "__main__":
    main()
