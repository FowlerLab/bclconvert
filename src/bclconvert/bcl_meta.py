"""Illumina BCL run metadata parser (RunInfo.xml & RunParameters.xml)."""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any


@dataclass
class ReadSpec:
    """Single read element from RunInfo.xml."""

    number: int
    num_cycles: int
    is_indexed: bool
    is_reverse_complement: bool | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class BclRunMetadata:
    """Structured metadata parsed from an Illumina BCL run directory."""

    bcl_dir: str
    run_id: str
    run_date: str
    instrument_id: str
    instrument_type: str
    flowcell_id: str
    kit_name: str
    lane_count: int
    reads: list[ReadSpec] = field(default_factory=list)
    read_structure: str = ""
    r1_cycles: int = 0
    r2_cycles: int = 0
    i7_cycles: int = 0
    i5_cycles: int = 0
    i7_is_reverse_complement: bool | None = None
    i5_is_reverse_complement: bool | None = None
    is_two_channel: bool = True
    first_tile: str | None = None
    rta_complete: bool = False
    copy_complete: bool = False
    bcl_files_present: bool = False
    interop_present: bool = False
    warnings: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["reads"] = [r.to_dict() for r in self.reads]
        return d


def _parse_bool_attr(val: str | None) -> bool | None:
    if val is None:
        return None
    s = val.strip().upper()
    if s in ("Y", "YES", "TRUE", "1"):
        return True
    if s in ("N", "NO", "FALSE", "0"):
        return False
    return None


def _infer_instrument_type(instrument_id: str, params_root: ET.Element | None) -> tuple[str, bool]:
    """Return (instrument_type_label, is_two_channel)."""
    if params_root is not None:
        for tag in ("InstrumentType", "ApplicationName", "Application", "SystemSuiteVersion"):
            el = params_root.find(f".//{tag}")
            if el is not None and el.text and el.text.strip():
                txt = el.text.strip()
                low = txt.lower()
                if "nextseq 2000" in low or "nextseq 1000" in low:
                    return txt, True
                if "novaseq x" in low:
                    return txt, True
                if "novaseq" in low:
                    return txt, True
                if "nextseq" in low:
                    return txt, True
                if "miseq" in low:
                    return txt, False
                if "hiseq" in low:
                    return txt, False

    iid = instrument_id.strip().upper()
    if iid.startswith("VH"):
        return "NextSeq 2000", True
    if iid.startswith("VL"):
        return "NextSeq 1000", True
    if iid.startswith("LH"):
        return "NovaSeq X", True
    if iid.startswith("A") and len(iid) >= 5:
        return "NovaSeq 6000", True
    if iid.startswith(("NB", "NS", "NDX")):
        return "NextSeq 500/550", True
    if iid.startswith("MN"):
        return "MiniSeq", True
    if iid.startswith("M"):
        return "MiSeq", False
    return "Illumina", True


def _infer_kit_name(params_root: ET.Element | None, reads: list[ReadSpec]) -> str:
    """Best-effort extraction of kit/flowcell type (e.g. 'P4 50', 'P1 300') from RunParameters.xml."""
    if params_root is not None:
        # NextSeq 1000/2000 & NovaSeq X store cartridge/flowcell names in ConsumableInfo or FlowCellType
        parts: list[str] = []
        for tag in ("FlowCellMode", "FlowCellType", "FlowCellName", "CartridgeMode", "ReagentKitName"):
            el = params_root.find(f".//{tag}")
            if el is not None and el.text and el.text.strip():
                val = el.text.strip()
                if val not in parts:
                    parts.append(val)
        if not parts:
            for cons in params_root.findall(".//ConsumableInfo"):
                ctype = (cons.findtext("Type") or "").strip().lower()
                name = (cons.findtext("Name") or "").strip()
                mode = (cons.findtext("Mode") or "").strip()
                if "cartridge" in ctype or "flowcell" in ctype or "reagent" in ctype:
                    tok = name or mode
                    if tok and tok not in parts:
                        parts.append(tok)
        if parts:
            # Drop shorter prefixes already contained inside a fuller kit name (e.g. 'P4' + 'P4 50' -> 'P4 50')
            dedup: list[str] = []
            for p in parts:
                if any(p != q and p.lower() in q.lower() for q in parts):
                    continue
                dedup.append(p)
            return " ".join((dedup or parts)[:2])

    # Fallback from total template cycles
    tmpl_cycles = sum(r.num_cycles for r in reads if not r.is_indexed)
    return f"{tmpl_cycles}c" if tmpl_cycles else ""


def _normalize_run_date(raw_date: str, run_id: str) -> str:
    """Normalize RunInfo Date or YYMMDD/YYYYMMDD run_id prefix into YYYY-MM-DD."""
    s = (raw_date or "").strip()
    # ISO timestamp e.g. 2026-12-17T10:22:11Z
    m = re.match(r"^(\d{4})-(\d{2})-(\d{2})", s)
    if m:
        return f"{m.group(1)}-{m.group(2)}-{m.group(3)}"
    # Compact YYMMDD or YYYYMMDD
    m = re.match(r"^(\d{8})\b", s)
    if m:
        d = m.group(1)
        return f"{d[0:4]}-{d[4:6]}-{d[6:8]}"
    m = re.match(r"^(\d{6})\b", s)
    if m:
        d = m.group(1)
        return f"20{d[0:2]}-{d[2:4]}-{d[4:6]}"
    # Slash date M/D/YYYY
    m = re.match(r"^(\d{1,2})/(\d{1,2})/(\d{4})", s)
    if m:
        return f"{m.group(3)}-{int(m.group(1)):02d}-{int(m.group(2)):02d}"

    # Fallback to run_id prefix
    m = re.match(r"^(\d{8})(?:_|$)", run_id)
    if m:
        d = m.group(1)
        return f"{d[0:4]}-{d[4:6]}-{d[6:8]}"
    m = re.match(r"^(\d{6})(?:_|$)", run_id)
    if m:
        d = m.group(1)
        return f"20{d[0:2]}-{d[2:4]}-{d[4:6]}"
    return ""


def _find_run_parameters(bcl_path: Path) -> Path | None:
    for name in ("RunParameters.xml", "runParameters.xml"):
        cand = bcl_path / name
        if cand.is_file():
            return cand
    return None


def _has_bcl_files(bcl_path: Path) -> bool:
    bc_dir = bcl_path / "Data" / "Intensities" / "BaseCalls"
    if not bc_dir.is_dir():
        return False
    for pat in ("*.cbcl", "*.bcl", "*.bcl.gz", "*.bcl.bgzf"):
        if next(bc_dir.rglob(pat), None) is not None:
            return True
    return False


def inspect_bcl_dir(bcl_dir: Path) -> BclRunMetadata:
    """Parse RunInfo.xml and optional RunParameters.xml from an Illumina BCL run folder."""
    bcl_path = Path(bcl_dir).resolve()
    if not bcl_path.is_dir():
        raise FileNotFoundError(f"BCL run directory not found: {bcl_path}")

    run_info_path = bcl_path / "RunInfo.xml"
    if not run_info_path.is_file():
        raise FileNotFoundError(f"RunInfo.xml not found inside BCL directory: {bcl_path}")

    tree = ET.parse(run_info_path)
    root = tree.getroot()
    run_el = root.find("Run")
    if run_el is None:
        raise ValueError(f"Invalid RunInfo.xml (missing <Run> element): {run_info_path}")

    run_id = (run_el.attrib.get("Id") or bcl_path.name).strip()
    flowcell_id = (run_el.findtext("Flowcell") or "").strip()
    instrument_id = (run_el.findtext("Instrument") or "").strip()
    raw_date = (run_el.findtext("Date") or "").strip()
    run_date = _normalize_run_date(raw_date, run_id)

    reads: list[ReadSpec] = []
    for r_el in run_el.findall("./Reads/Read"):
        num = int(r_el.attrib.get("Number", len(reads) + 1))
        cycles = int(r_el.attrib["NumCycles"])
        is_idx = _parse_bool_attr(r_el.attrib.get("IsIndexedRead")) or False
        is_rc = _parse_bool_attr(r_el.attrib.get("IsReverseComplement"))
        reads.append(ReadSpec(number=num, num_cycles=cycles, is_indexed=is_idx, is_reverse_complement=is_rc))
    reads.sort(key=lambda r: r.number)

    tmpl_reads = [r for r in reads if not r.is_indexed]
    idx_reads = [r for r in reads if r.is_indexed]
    r1_cycles = tmpl_reads[0].num_cycles if len(tmpl_reads) >= 1 else 0
    r2_cycles = tmpl_reads[1].num_cycles if len(tmpl_reads) >= 2 else 0
    i7_cycles = idx_reads[0].num_cycles if len(idx_reads) >= 1 else 0
    i5_cycles = idx_reads[1].num_cycles if len(idx_reads) >= 2 else 0
    i7_rc = idx_reads[0].is_reverse_complement if len(idx_reads) >= 1 else None
    i5_rc = idx_reads[1].is_reverse_complement if len(idx_reads) >= 2 else None
    read_structure = "-".join(str(r.num_cycles) for r in reads)

    layout_el = run_el.find("FlowcellLayout")
    lane_count = int(layout_el.attrib.get("LaneCount", "1")) if layout_el is not None else 1

    first_tile: str | None = None
    tile_el = run_el.find("./FlowcellLayout/TileSet/Tiles/Tile")
    if tile_el is not None and tile_el.text and tile_el.text.strip():
        t_raw = tile_el.text.strip()
        # Normalize e.g. "1_11101" -> "s_1_11101"
        first_tile = t_raw if t_raw.startswith("s_") else f"s_{t_raw}"
    elif layout_el is not None:
        first_tile = "s_1_11101"

    params_root: ET.Element | None = None
    params_path = _find_run_parameters(bcl_path)
    warnings: list[str] = []
    if params_path is not None:
        try:
            params_root = ET.parse(params_path).getroot()
        except Exception as exc:
            warnings.append(f"Could not parse {params_path.name}: {exc}")

    instrument_type, is_two_channel = _infer_instrument_type(instrument_id, params_root)
    kit_name = _infer_kit_name(params_root, reads)

    rta_complete = (bcl_path / "RTAComplete.txt").is_file()
    copy_complete = (bcl_path / "CopyComplete.txt").is_file()
    bcl_present = _has_bcl_files(bcl_path)
    interop_present = (bcl_path / "InterOp").is_dir()

    if not rta_complete:
        warnings.append("RTAComplete.txt not found — verify sequencing run finished before demuxing.")
    if not bcl_present:
        warnings.append("No .bcl/.cbcl files detected under Data/Intensities/BaseCalls.")

    return BclRunMetadata(
        bcl_dir=str(bcl_path),
        run_id=run_id,
        run_date=run_date,
        instrument_id=instrument_id,
        instrument_type=instrument_type,
        flowcell_id=flowcell_id,
        kit_name=kit_name,
        lane_count=lane_count,
        reads=reads,
        read_structure=read_structure,
        r1_cycles=r1_cycles,
        r2_cycles=r2_cycles,
        i7_cycles=i7_cycles,
        i5_cycles=i5_cycles,
        i7_is_reverse_complement=i7_rc,
        i5_is_reverse_complement=i5_rc,
        is_two_channel=is_two_channel,
        first_tile=first_tile,
        rta_complete=rta_complete,
        copy_complete=copy_complete,
        bcl_files_present=bcl_present,
        interop_present=interop_present,
        warnings=warnings,
    )
