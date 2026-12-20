"""Preserve and open a cohort of existing, immutable prepared report sources."""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import re
import shutil
from pathlib import Path


PREPARATION_VERSION = 4
PACK_SCHEMA = "gaph_prepared_report_source_v1"
DATASET_SCHEMA = "gaph_prepared_report_dataset_v1"


def sha256_file(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def verify_prepared_file(directory, relative, expected):
    path = directory / relative
    path.resolve().relative_to(directory.resolve())
    before = path.stat()
    if before.st_size != expected["size_bytes"] or not path.is_file():
        raise ValueError(f"Prepared source file changed: {path}")
    if before.st_mtime_ns != expected["mtime_ns"]:
        digest = sha256_file(path)
        after = path.stat()
        if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns) or digest != expected["sha256"]:
            raise ValueError(f"Prepared source checksum mismatch: {path}")


def validate_prepared_receipt(directory, payload, archive_tree_sha256, version, *, removable=()):
    if (payload.get("schema") != PACK_SCHEMA or payload.get("preparation_version") != version
            or payload.get("archive_tree_sha256") != archive_tree_sha256):
        raise ValueError(f"Prepared source identity mismatch: {directory}")
    observed = set()
    if directory.is_symlink():
        raise ValueError(f"Prepared source must not contain symlinks: {directory}")
    for path in directory.rglob("*"):
        if path.is_symlink():
            raise ValueError(f"Prepared source must not contain symlinks: {path}")
        if path.is_file():
            observed.add(str(path.relative_to(directory)))
        elif not path.is_dir():
            raise ValueError(f"Unexpected prepared source member: {path}")
    if observed - set(removable) != set(payload["outputs"]) | {"prepared_source.json"}:
        raise ValueError(f"Prepared source membership changed: {directory}")
    for relative, expected in payload["outputs"].items():
        verify_prepared_file(directory, relative, expected)


def _option_values(command: list[str], option: str) -> list[str]:
    values = []
    for index, value in enumerate(command):
        if value == option:
            if index + 1 == len(command):
                raise ValueError(f"Preparation profile has no value for {option}")
            values.append(command[index + 1])
    return values


def _valid_run_ids(command):
    run_ids = _option_values(command, "--gdrive-run-id")
    if (not run_ids or len(run_ids) != len(set(run_ids))
            or any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", run) for run in run_ids)):
        raise ValueError("Preparation profile must identify distinct archived runs")
    return run_ids


def _snapshot_bindings(path, snapshot_id):
    if snapshot_id is None:
        return {}
    if not re.fullmatch(r"[a-f0-9]{64}", snapshot_id) or sha256_file(path) != snapshot_id:
        raise ValueError(f"gnomAD snapshot digest mismatch: {path}")
    snapshot = json.loads(path.read_text())
    if (snapshot.get("schema") != "gaph_gnomad_supplement_v1" or snapshot.get("dataset") != "gnomad_r4"
            or snapshot.get("reference_genome") != "GRCh38"):
        raise ValueError(f"Unsupported supplement snapshot: {path}")
    bindings = {value["run_id"]: value for value in snapshot["sources"].values()}
    if not bindings or len(bindings) != len(snapshot["sources"]):
        raise ValueError("Supplement must identify distinct source runs")
    return bindings


def _verify_binding(run_id, receipt, bindings):
    if not bindings:
        return
    binding = bindings.get(run_id)
    if (binding is None or binding["archive_tree_sha256"] != receipt["archive_tree_sha256"]
            or binding["root_manifest_sha256"] != receipt["outputs"]["run_manifest.json"]["sha256"]
            or binding["evidence_tree_sha256"] != receipt["source"]["evidence_inventory"]["tree_sha256"]):
        raise ValueError(f"Supplement does not bind prepared source {run_id}")


def _archive_root(receipt, run_id, expected_root):
    uri = receipt["archive_uri"]
    suffix = f"/runs/{run_id}"
    if not uri.endswith(suffix) or not uri.removesuffix(suffix):
        raise ValueError(f"Invalid prepared source archive URI: {uri}")
    root = uri.removesuffix(suffix)
    if expected_root is not None and root != expected_root:
        raise ValueError(f"Prepared source archive URI mismatch: {uri}")
    return root


def _link_file(source, destination):
    try:
        os.link(source, destination)
    except FileExistsError:
        if not os.path.samefile(source, destination):
            raise ValueError(f"Existing staged file is not the expected hardlink: {destination}")
    return destination


def preserve_prepared_dataset(source_root: Path, destination: Path, profile_path: Path,
                              producer_commit: str) -> Path:
    """Publish the completed packs from a report, without duplicating their file contents.

    Keep incomplete hardlinks in a private staging directory for retry. A published
    manifest is visible only after every requested pack has been linked and checked.
    The source report can continue reading its own pack paths during preservation.
    """
    source_root = source_root.resolve(strict=True)
    destination = destination.resolve()
    if destination == source_root or source_root in destination.parents or destination in source_root.parents:
        raise ValueError("Permanent dataset must be outside the report's source workspace")
    if not re.fullmatch(r"[a-f0-9]{40}", producer_commit):
        raise ValueError("Record the full producer Git commit")
    profile_bytes = profile_path.read_bytes()
    profile = json.loads(profile_bytes)
    command = profile["command"]
    run_ids = _valid_run_ids(command)
    roots = _option_values(command, "--analytics-root")
    policies = _option_values(command, "--cache-policy")
    if len(roots) != 1 or len(policies) > 1:
        raise ValueError("Preparation profile must identify one analytics workspace and cache policy")
    root = Path(roots[0]).resolve()
    policy = policies[0] if policies else "keep"
    expected_parent = root / ("cache" if policy == "keep" else "work") / "gdrive"
    if source_root.parent != expected_parent or policy not in ("keep", "discard"):
        raise ValueError("Prepared source root does not match the report preparation profile")
    recorded_roots = {stage["metrics"]["prepared_source_root"] for stage in profile.get("stages", [])
                      if "prepared_source_root" in stage.get("metrics", {})}
    if recorded_roots and recorded_roots != {str(source_root)}:
        raise ValueError("Prepared source root differs from the recorded preparation root")
    snapshots = _option_values(command, "--gnomad-reannotation")
    if len(snapshots) > 1:
        raise ValueError("Preparation profile repeats its supplement")
    snapshot = Path(snapshots[0]) if snapshots else None
    snapshot_id = snapshot.stem if snapshot else None
    bindings = _snapshot_bindings(snapshot, snapshot_id)
    archive_roots = _option_values(command, "--gdrive-root")
    if len(archive_roots) > 1:
        raise ValueError("Preparation profile repeats its archive root")
    archive_root = archive_roots[0].rstrip("/") if archive_roots else None

    source_packs = {}
    for receipt_path in source_root.glob("*/prepared/*/prepared_source.json"):
        run_id = receipt_path.parent.name
        if run_id not in run_ids:
            continue
        if run_id in source_packs:
            raise ValueError(f"Multiple prepared packs for {run_id}")
        if receipt_path.resolve() != receipt_path:
            raise ValueError(f"Prepared source path traverses a symlink: {receipt_path}")
        source_packs[run_id] = receipt_path.parent
    if set(source_packs) != set(run_ids):
        raise ValueError(f"Missing completed packs: {sorted(set(run_ids) - set(source_packs))}")

    destination.parent.mkdir(parents=True, exist_ok=True)
    if source_root.stat().st_dev != destination.parent.stat().st_dev:
        raise ValueError("Hardlink preservation requires the same filesystem")
    staging = destination.with_name(destination.name + ".partial")
    with (destination.parent / ".prepared_dataset.lock").open("a+b") as lock:
        fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        if destination.exists():
            raise FileExistsError(destination)
        staging.mkdir(exist_ok=True)
        if staging.is_symlink():
            raise ValueError(f"Unsafe staging directory: {staging}")
        if any(path.is_symlink() for path in staging.rglob("*")):
            raise ValueError(f"Unsafe symlink in staging directory: {staging}")
        batches = staging / "batches"
        batches.mkdir(exist_ok=True)
        entries = []
        for index, run_id in enumerate(run_ids, 1):
            source = source_packs[run_id]
            receipt = json.loads((source / "prepared_source.json").read_text())
            archive_hash = source.parents[1].name
            if not re.fullmatch(r"[a-f0-9]{64}", archive_hash):
                raise ValueError(f"Invalid archive tree hash: {source}")
            archive_root = _archive_root(receipt, run_id, archive_root)
            _verify_binding(run_id, receipt, bindings)
            target = batches / run_id
            shutil.copytree(source, target, symlinks=True, copy_function=_link_file, dirs_exist_ok=True)
            validate_prepared_receipt(target, receipt, archive_hash, PREPARATION_VERSION)
            receipt_hash = sha256_file(target / "prepared_source.json")
            entries.append({"run_id": run_id, "archive_tree_sha256": archive_hash,
                            "receipt_sha256": receipt_hash})
            print(f"Preserved {run_id} ({index}/{len(run_ids)})", flush=True)
        (staging / "preparation_profile.json").write_bytes(profile_bytes)
        if snapshot:
            (staging / "gnomad_snapshot.json").write_bytes(snapshot.read_bytes())
            _snapshot_bindings(staging / "gnomad_snapshot.json", snapshot_id)
        manifest = {"schema": DATASET_SCHEMA, "preparation_version": PREPARATION_VERSION,
                    "producer_commit": producer_commit, "gnomad_supplement": snapshot_id,
                    "preparation_profile_sha256": hashlib.sha256(profile_bytes).hexdigest(), "sources": entries}
        (staging / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        staging.rename(destination)
    return destination


def load_prepared_dataset(directory: Path, *, run_ids: tuple[str, ...] | None = None):
    """Reopen verified sources, optionally selecting named batches of the dataset."""
    from analytics.io.archive_sources import load_prepared_source

    directory = directory.resolve(strict=True)
    manifest = json.loads((directory / "manifest.json").read_text())
    if (manifest.get("schema") != DATASET_SCHEMA or manifest.get("preparation_version") != PREPARATION_VERSION):
        raise ValueError(f"Unsupported prepared dataset: {directory}")
    if not re.fullmatch(r"[a-f0-9]{40}", manifest.get("producer_commit", "")):
        raise ValueError("Prepared dataset lacks the producer Git commit")
    profile = directory / "preparation_profile.json"
    if sha256_file(profile) != manifest["preparation_profile_sha256"]:
        raise ValueError(f"Preparation profile changed: {profile}")
    command = json.loads(profile.read_text())["command"]
    entries = manifest["sources"]
    if [entry["run_id"] for entry in entries] != _valid_run_ids(command):
        raise ValueError("Prepared dataset membership differs from preparation profile")
    if {member.name for member in (directory / "batches").iterdir()} != {entry["run_id"] for entry in entries}:
        raise ValueError("Prepared dataset members differ from its manifest")
    selected = None if run_ids is None else set(run_ids)
    if selected is not None and (
        not selected or len(selected) != len(run_ids)
        or selected - {entry["run_id"] for entry in entries}
    ):
        raise ValueError("Prepared dataset selection must identify distinct existing batches")
    snapshot_id = manifest["gnomad_supplement"]
    selected_snapshots = _option_values(command, "--gnomad-reannotation")
    if selected_snapshots != [] and (len(selected_snapshots) != 1 or Path(selected_snapshots[0]).stem != snapshot_id):
        raise ValueError("Prepared dataset supplement differs from preparation profile")
    if not selected_snapshots and snapshot_id is not None:
        raise ValueError("Unexpected supplement in prepared dataset")
    bindings = _snapshot_bindings(directory / "gnomad_snapshot.json", snapshot_id)
    archive_roots = _option_values(command, "--gdrive-root")
    if len(archive_roots) > 1:
        raise ValueError("Preparation profile repeats its archive root")
    archive_root = archive_roots[0].rstrip("/") if archive_roots else None
    sources = []
    for entry in entries:
        run_id = entry["run_id"]
        if selected is not None and run_id not in selected:
            continue
        pack = directory / "batches" / run_id
        if pack.resolve() != pack:
            raise ValueError(f"Unsafe prepared dataset member: {pack}")
        receipt_path = pack / "prepared_source.json"
        if sha256_file(receipt_path) != entry["receipt_sha256"]:
            raise ValueError(f"Prepared source receipt changed: {receipt_path}")
        receipt = json.loads(receipt_path.read_text())
        if not re.fullmatch(r"[a-f0-9]{64}", entry["archive_tree_sha256"]):
            raise ValueError(f"Prepared dataset source provenance mismatch: {pack}")
        archive_root = _archive_root(receipt, run_id, archive_root)
        _verify_binding(run_id, receipt, bindings)
        sources.append(load_prepared_source(pack, entry["archive_tree_sha256"]))
    return tuple(sources), snapshot_id


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-root", type=Path, required=True)
    parser.add_argument("--destination", type=Path, required=True)
    parser.add_argument("--preparation-profile", type=Path, required=True)
    parser.add_argument("--producer-commit", required=True)
    args = parser.parse_args()
    result = preserve_prepared_dataset(args.source_root, args.destination, args.preparation_profile, args.producer_commit)
    print(f"Published prepared dataset: {result}", flush=True)


if __name__ == "__main__":
    main()
