"""bcl-convert execution wrapper, Undetermined isolation, and read-only output locking."""

from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

from bclconvert.bcl_meta import inspect_bcl_dir


def detect_bcl_convert_version(bcl_convert_bin: str = "bcl-convert") -> str | None:
    """Return bcl-convert version string (e.g. '4.4.6' from '00.000.000.4.4.6') or None if unavailable."""
    exe = shutil.which(bcl_convert_bin)
    if exe is None:
        return None
    try:
        proc = subprocess.run([exe, "-V"], capture_output=True, text=True, timeout=10)
        text = (proc.stdout or "") + "\n" + (proc.stderr or "")
        # Illumina bcl-convert prints e.g. "bcl-convert Version 00.000.000.4.4.6"
        m_full = re.search(r"(?:\d+\.){2,}\d+", text)
        if m_full:
            raw_ver = m_full.group(0)
            parts = raw_ver.split(".")
            while len(parts) > 3 and all(ch == "0" for ch in parts[0]):
                parts.pop(0)
            return ".".join(parts)
        return text.strip().splitlines()[0] if text.strip() else None
    except Exception:
        return None


def version_at_least(ver: str | None, major: int, minor: int) -> bool:
    """Return True if parsed semver is >= (major, minor)."""
    if not ver:
        return False
    m = re.match(r"^(\d+)\.(\d+)", ver.strip())
    if not m:
        return False
    return (int(m.group(1)), int(m.group(2))) >= (major, minor)


def isolate_undetermined_fastqs(demux_dir: Path) -> list[str]:
    """Move Undetermined_S0_*.fastq.gz into <demux_dir>/undetermined/ so downstream globs stay clean."""
    d = Path(demux_dir)
    moved: list[str] = []
    undets = sorted(
        p for p in d.iterdir() if p.is_file() and p.name.startswith("Undetermined_") and p.name.endswith(".fastq.gz")
    )
    if not undets:
        return moved
    u_dir = d / "undetermined"
    u_dir.mkdir(parents=True, exist_ok=True)
    for src in undets:
        dst = u_dir / src.name
        shutil.move(str(src), str(dst))
        moved.append(str(dst))
    return moved


def archive_pooling_sheet(pooling_sheet: Path, demux_dir: Path) -> Path:
    """Save a verbatim read-only copy of the source Google Sheet pooling export inside demux_dir."""
    src = Path(pooling_sheet).resolve()
    dst = Path(demux_dir) / "gsheet_pooling_sheet.csv"
    if dst.exists():
        try:
            os.chmod(dst, 0o644)
        except OSError:
            pass
    shutil.copy2(src, dst)
    try:
        os.chmod(dst, 0o444)
    except OSError:
        pass
    return dst


def lock_demux_outputs(demux_dir: Path) -> int:
    """Set read-only (0o444) permissions on demuxed FASTQs, SampleSheet.csv, and Reports/*."""
    d = Path(demux_dir)
    count = 0
    targets: list[Path] = []
    targets.extend(d.glob("*.fastq.gz"))
    if (d / "undetermined").is_dir():
        targets.extend((d / "undetermined").glob("*.fastq.gz"))
    for name in ("SampleSheet.csv", "gsheet_pooling_sheet.csv"):
        p = d / name
        if p.is_file():
            targets.append(p)
    if (d / "Reports").is_dir():
        targets.extend(p for p in (d / "Reports").rglob("*") if p.is_file())

    for p in targets:
        try:
            os.chmod(p, 0o444)
            count += 1
        except OSError:
            pass
    return count


def run_bcl_convert(
    bcl_dir: Path,
    sample_sheet: Path,
    demux_dir: Path,
    *,
    bcl_convert_bin: str = "bcl-convert",
    threads: int = 8,
    strict_mode: bool = True,
    force: bool = False,
    extra_args: list[str] | None = None,
) -> dict[str, Any]:
    """Execute bcl-convert into demux_dir, isolate Undetermined FASTQs, and copy SampleSheet.csv."""
    bcl_path = Path(bcl_dir).resolve()
    sheet_path = Path(sample_sheet).resolve()
    out_path = Path(demux_dir).resolve()

    if not bcl_path.is_dir():
        raise FileNotFoundError(f"BCL run directory not found: {bcl_path}")
    if not sheet_path.is_file():
        raise FileNotFoundError(f"SampleSheet not found: {sheet_path}")

    # Safety: refuse to silently overwrite an existing completed demux directory
    existing_fqs = list(out_path.glob("*.fastq.gz")) if out_path.is_dir() else []
    if existing_fqs and not force:
        raise FileExistsError(
            f"Output directory {out_path} already contains {len(existing_fqs)} FASTQ files. "
            "Use a versioned directory (e.g. demux_v2/) or pass --force explicitly."
        )

    exe = shutil.which(bcl_convert_bin)
    if exe is None:
        raise FileNotFoundError(
            f"`{bcl_convert_bin}` binary not found on PATH. Load the cluster module first "
            "(e.g. `module load bcl-convert/4.4.6`)."
        )

    out_path.mkdir(parents=True, exist_ok=True)
    bcl_ver = detect_bcl_convert_version(exe)
    meta = inspect_bcl_dir(bcl_path)

    # Copy exact SampleSheet.csv into demux_dir before invoking bcl-convert
    canonical_sheet = out_path / "SampleSheet.csv"
    if sheet_path != canonical_sheet:
        shutil.copy2(sheet_path, canonical_sheet)

    t_conv = max(1, threads)
    t_comp = max(1, threads)
    t_decomp = max(1, min(threads, 4))

    cmd = [
        exe,
        "--bcl-input-directory",
        str(bcl_path),
        "--output-directory",
        str(out_path),
        "--sample-sheet",
        str(canonical_sheet),
        "--strict-mode",
        "true" if strict_mode else "false",
        "--bcl-num-conversion-threads",
        str(t_conv),
        "--bcl-num-compression-threads",
        str(t_comp),
        "--bcl-num-decompression-threads",
        str(t_decomp),
        "--force",
    ]
    if extra_args:
        cmd.extend(extra_args)

    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"bcl-convert exited with code {proc.returncode}.\n"
            f"Command: {' '.join(cmd)}\n"
            f"STDERR:\n{proc.stderr[-3000:]}\nSTDOUT:\n{proc.stdout[-1500:]}"
        )

    moved_undets = isolate_undetermined_fastqs(out_path)

    return {
        "bcl_dir": str(bcl_path),
        "run_id": meta.run_id,
        "demux_dir": str(out_path),
        "sample_sheet": str(canonical_sheet),
        "bcl_convert_bin": exe,
        "bcl_convert_version": bcl_ver or "unknown",
        "command": cmd,
        "isolated_undetermined": moved_undets,
    }
