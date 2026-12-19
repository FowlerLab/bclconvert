"""Stage raw Illumina BCL runs from instrument drop folders into raw_data/illumina with SHA-256 verification."""

from __future__ import annotations

import getpass
import hashlib
import json
import os
import shlex
import shutil
import socket
import subprocess
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from bclconvert.provenance import _atomic_write_shared, verify_demux

INGEST_MANIFEST_FILENAME = "ingest_manifest.json"
_HASH_CHUNK_BYTES = 4 * 1024 * 1024  # 4 MiB chunks


def _utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def check_source_ready(
    source_dir: Path,
    *,
    allow_incomplete: bool = False,
) -> dict[str, bool]:
    """Verify an instrument BCL drop folder has RunInfo.xml, RTAComplete.txt, and CopyComplete.txt before copying.

    Note: Even on direct-to-NFS NextSeq 2000 drops, the instrument writes `RTAComplete.txt` when basecalling
    ends and writes `CopyComplete.txt` later after post-run wrap-up (`RunCompletionStatus.xml`, `Manifest.tsv`,
    final `RunParameters.xml`, `PrimaryAnalysisMetrics.csv`, `Logs.zip`). Requiring both ensures a complete archive.
    """
    src = Path(source_dir).resolve()
    if not src.is_dir():
        raise FileNotFoundError(f"Instrument source directory not found: {src}")
    if not (src / "RunInfo.xml").is_file():
        raise FileNotFoundError(f"RunInfo.xml not found in source directory: {src}")

    rta = (src / "RTAComplete.txt").is_file()
    copy_done = (src / "CopyComplete.txt").is_file()
    missing: list[str] = []
    if not rta:
        missing.append("RTAComplete.txt")
    if not copy_done:
        missing.append("CopyComplete.txt")
    if missing and not allow_incomplete:
        raise RuntimeError(
            f"Source run {src} is missing completion marker(s): {', '.join(missing)}. "
            "Wait until instrument run & post-run wrap-up finish, or pass --allow-incomplete to override."
        )
    return {"rta_complete": rta, "copy_complete": copy_done}


def _hash_one_file(args: tuple[str, Path]) -> tuple[str, dict[str, Any]]:
    rel, path = args
    h = hashlib.sha256()
    size = 0
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(_HASH_CHUNK_BYTES)
            if not chunk:
                break
            h.update(chunk)
            size += len(chunk)
    return rel, {"size_bytes": size, "sha256": h.hexdigest()}


def hash_bcl_tree(root: Path, *, threads: int = 4) -> dict[str, dict[str, Any]]:
    """Hash all regular files under a BCL run root in parallel, ignoring demux* and ingest_manifest.json."""
    base = Path(root).resolve()
    work: list[tuple[str, Path]] = []
    for dirpath, dirnames, filenames in os.walk(base):
        rel_dir = Path(dirpath).relative_to(base)
        # Skip top-level demux* subdirectories so re-verification works after demultiplexing
        if rel_dir == Path("."):
            dirnames[:] = sorted(d for d in dirnames if not d.startswith("demux"))
        else:
            dirnames.sort()
        for fname in sorted(filenames):
            if rel_dir == Path(".") and fname == INGEST_MANIFEST_FILENAME:
                continue
            full = Path(dirpath) / fname
            if full.is_symlink() or not full.is_file():
                continue
            rel_posix = (rel_dir / fname).as_posix() if rel_dir != Path(".") else fname
            work.append((rel_posix, full))

    out: dict[str, dict[str, Any]] = {}
    max_w = max(1, min(threads, len(work) or 1))
    with ThreadPoolExecutor(max_workers=max_w) as pool:
        for rel, meta in pool.map(_hash_one_file, work):
            out[rel] = meta
    return out


def compute_tree_digest(files_map: dict[str, dict[str, Any]]) -> str:
    """Compute a deterministic SHA-256 summary digest across all (rel_path, size_bytes, sha256) entries."""
    h = hashlib.sha256()
    for rel in sorted(files_map.keys()):
        meta = files_map[rel]
        h.update(f"{rel}\t{meta['size_bytes']}\t{meta['sha256']}\n".encode("utf-8"))
    return h.hexdigest()


def _copy_run_tree(source_dir: Path, dest_dir: Path, *, use_rsync: bool = True) -> str:
    """Copy source BCL folder into dest_dir preserving directory tree and setting group-readable permissions."""
    src = Path(source_dir).resolve()
    dst = Path(dest_dir).resolve()
    dst.mkdir(parents=True, exist_ok=True)

    rsync_bin = shutil.which("rsync") if use_rsync else None
    if rsync_bin is not None:
        cmd = [
            rsync_bin,
            "-rlt",
            "--no-perms",
            "--no-owner",
            "--no-group",
            "--chmod=Dg+rws,Fg+r",
            "--exclude",
            "demux*",
            "--exclude",
            INGEST_MANIFEST_FILENAME,
            f"{src}/",
            f"{dst}/",
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(
                f"rsync failed (exit {proc.returncode}):\n{proc.stderr[-2000:]}\n{proc.stdout[-1000:]}"
            )
        return "rsync"

    # Pure-Python fallback
    for dirpath, dirnames, filenames in os.walk(src):
        rel_dir = Path(dirpath).relative_to(src)
        if rel_dir == Path("."):
            dirnames[:] = [d for d in dirnames if not d.startswith("demux")]
        target_dir = dst / rel_dir
        target_dir.mkdir(parents=True, exist_ok=True)
        for fname in filenames:
            if rel_dir == Path(".") and fname == INGEST_MANIFEST_FILENAME:
                continue
            s_file = Path(dirpath) / fname
            if s_file.is_file() and not s_file.is_symlink():
                shutil.copy2(s_file, target_dir / fname)
    return "python_copy2"


def ingest_bcl_run(
    source_dir: Path,
    dest_root: Path,
    *,
    run_name: str | None = None,
    threads: int = 4,
    allow_incomplete: bool = False,
    verify_only: bool = False,
    force: bool = False,
    use_rsync: bool = True,
    operator: str | None = None,
) -> dict[str, Any]:
    """Copy a raw Illumina BCL folder into raw_data/illumina/<run_id> and independently SHA-256 verify every file."""
    src = Path(source_dir).resolve()
    root = Path(dest_root).resolve()
    eff_run_id = (run_name or src.name).strip()
    dst = (root / eff_run_id).resolve()

    if src == dst:
        raise ValueError(f"Source and destination directories are identical: {src}")

    markers = check_source_ready(src, allow_incomplete=allow_incomplete)
    manifest_path = dst / INGEST_MANIFEST_FILENAME

    if not verify_only:
        if dst.exists() and any(dst.iterdir()) and not force:
            raise FileExistsError(
                f"Destination directory {dst} already exists and is non-empty — refusing to overwrite anything in raw_data. "
                "Verify the target path, pass --verify-only to re-check hashes, or pass --force explicitly."
            )
        copy_method = _copy_run_tree(src, dst, use_rsync=use_rsync)
    else:
        if not dst.is_dir():
            raise FileNotFoundError(f"Destination run directory does not exist for --verify-only: {dst}")
        copy_method = "verify_only"

    # Independent end-to-end SHA-256 verification of source vs destination on disk
    src_hashes = hash_bcl_tree(src, threads=threads)
    dst_hashes = hash_bcl_tree(dst, threads=threads)

    missing_in_dest = sorted(k for k in src_hashes if k not in dst_hashes)
    extra_in_dest = sorted(k for k in dst_hashes if k not in src_hashes)
    mismatches: list[dict[str, Any]] = []
    for rel in sorted(set(src_hashes) & set(dst_hashes)):
        s_m = src_hashes[rel]
        d_m = dst_hashes[rel]
        if s_m["sha256"] != d_m["sha256"] or s_m["size_bytes"] != d_m["size_bytes"]:
            mismatches.append(
                {
                    "path": rel,
                    "source_size": s_m["size_bytes"],
                    "dest_size": d_m["size_bytes"],
                    "source_sha256": s_m["sha256"],
                    "dest_sha256": d_m["sha256"],
                }
            )

    verified = (len(missing_in_dest) == 0) and (len(mismatches) == 0)
    total_bytes = sum(v["size_bytes"] for v in dst_hashes.values())
    tree_sha256 = compute_tree_digest(dst_hashes)
    eff_op = (operator or "").strip() or getpass.getuser() or "unknown"

    manifest = {
        "schema_version": 1,
        "run_id": eff_run_id,
        "source_dir": str(src),
        "dest_dir": str(dst),
        "copy_method": copy_method,
        "verified": verified,
        "n_files": len(dst_hashes),
        "total_bytes": total_bytes,
        "tree_sha256": tree_sha256,
        "missing_in_dest": missing_in_dest,
        "extra_in_dest": extra_in_dest,
        "mismatches": mismatches,
        "rta_complete": markers["rta_complete"],
        "copy_complete": markers["copy_complete"],
        "ingested_at": _utc_now_iso(),
        "operator": eff_op,
        "hostname": socket.gethostname(),
        "source_cleaned_at": None,
        "source_cleaned_by": None,
        "files": dst_hashes,
    }
    _atomic_write_shared(manifest_path, json.dumps(manifest, indent=2) + "\n")

    if not verified:
        raise RuntimeError(
            f"SHA-256 verification FAILED after ingesting {src} -> {dst}: "
            f"{len(missing_in_dest)} missing, {len(mismatches)} hash mismatches. "
            f"See {manifest_path} for details."
        )

    return {
        "run_id": eff_run_id,
        "source_dir": str(src),
        "dest_dir": str(dst),
        "copy_method": copy_method,
        "verified": True,
        "n_files": len(dst_hashes),
        "total_bytes": total_bytes,
        "total_gb": round(total_bytes / (1024**3), 3),
        "tree_sha256": tree_sha256,
        "extra_in_dest": extra_in_dest,
        "manifest_path": str(manifest_path),
    }


def _is_unsafe_delete_path(p: Path) -> bool:
    """Guardrail against ever deleting root, home, or top-level shared roots."""
    resolved = p.resolve()
    if len(resolved.parts) <= 3:
        return True
    if resolved == Path.home().resolve():
        return True
    if resolved.name in ("raw_data", "illumina", "pacbio", "shared", "instrument", "nextseq"):
        return True
    return False


def cleanup_ingest_source(
    run_dir: Path,
    *,
    demux_dir: Path | None = None,
    allow_zero_reads: bool = False,
    execute: bool = False,
) -> dict[str, Any]:
    """Verify both ingest SHA-256 manifest and strict demux verification before cleaning up instrument source.

    Defaults to dry-run preview (`execute=False`); deletes source ONLY when `execute=True` and all gates pass.
    """
    rdir = Path(run_dir).resolve()
    manifest_path = rdir / INGEST_MANIFEST_FILENAME
    eff_demux = Path(demux_dir).resolve() if demux_dir is not None else (rdir / "demux")

    blockers: list[str] = []
    manifest: dict[str, Any] = {}
    if not manifest_path.is_file():
        blockers.append(f"Missing {INGEST_MANIFEST_FILENAME} in {rdir} — run `bclconvert ingest` first.")
    else:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        if not manifest.get("verified"):
            blockers.append(f"{manifest_path} is NOT marked verified=true.")

    src_str = str(manifest.get("source_dir") or "").strip()
    src_path = Path(src_str).resolve() if src_str else None
    if src_path is None:
        blockers.append("No source_dir recorded in ingest_manifest.json.")
    else:
        if src_path == rdir:
            blockers.append("source_dir equals dest_dir — refusing to delete destination.")
        if _is_unsafe_delete_path(src_path):
            blockers.append(f"Refusing unsafe deletion target: {src_path}")
        if not src_path.exists():
            blockers.append(f"Source directory already removed or not found: {src_path}")

    # Gate 2: Demux verification must pass before cleaning up instrument copy
    demux_check = verify_demux(eff_demux, allow_zero_reads=allow_zero_reads)
    if not demux_check.get("ok"):
        blockers.append(
            f"Demux verification failed for {eff_demux}: {'; '.join(demux_check.get('errors') or ['unknown'])}"
        )

    manual_cmd = f"rm -rf {shlex.quote(str(src_path))}" if src_path is not None else ""
    total_bytes = int(manifest.get("total_bytes") or 0)
    eligible = len(blockers) == 0

    result: dict[str, Any] = {
        "eligible": eligible,
        "dry_run": not execute,
        "deleted": False,
        "run_id": manifest.get("run_id") or rdir.name,
        "source_dir": str(src_path) if src_path else "",
        "dest_dir": str(rdir),
        "demux_dir": str(eff_demux),
        "n_files": int(manifest.get("n_files") or 0),
        "total_gb": round(total_bytes / (1024**3), 3),
        "tree_sha256": manifest.get("tree_sha256", ""),
        "demux_verified": bool(demux_check.get("ok")),
        "blockers": blockers,
        "manual_command": manual_cmd,
    }

    if not eligible or not execute:
        return result

    assert src_path is not None
    try:
        shutil.rmtree(src_path)
    except PermissionError as exc:
        result["blockers"].append(
            f"PermissionError deleting {src_path} ({exc}). If owned by an instrument account, run manually: {manual_cmd}"
        )
        return result

    manifest["source_cleaned_at"] = _utc_now_iso()
    manifest["source_cleaned_by"] = getpass.getuser() or "unknown"
    _atomic_write_shared(manifest_path, json.dumps(manifest, indent=2) + "\n")
    result["deleted"] = True
    return result
