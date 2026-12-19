"""UW GS SGE cluster script generator for 1-tile probe and full bcl-convert/4.4.6 demux runs."""

from __future__ import annotations

import sys
from pathlib import Path

DEFAULT_BCLCONVERT_MODULE = "bcl-convert/4.4.6"


def _default_cli_cmd() -> str:
    """Resolve active venv's bclconvert binary if present, else `uv run bclconvert`."""
    cand = Path(sys.executable).resolve().parent / "bclconvert"
    if cand.exists():
        return str(cand)
    return "uv run bclconvert"


def _module_load_snippet(module_name: str) -> str:
    return f"""set +u
if ! command -v module >/dev/null 2>&1; then
  for init in /etc/profile.d/modules.sh /usr/share/Modules/init/bash /opt/modules/init/bash; do
    if [ -f "$init" ]; then
      # shellcheck disable=SC1090
      source "$init"
      break
    fi
  done
fi
module load {module_name}
set -u"""


def write_sge_scripts(
    *,
    bcl_dir: Path,
    sample_sheet: Path,
    demux_dir: Path,
    output_dir: Path | None = None,
    pooling_sheet: Path | None = None,
    illumina_root: Path | None = None,
    operator: str | None = None,
    sheet_source: str | None = None,
    bcl_convert_module: str = DEFAULT_BCLCONVERT_MODULE,
    cpus: int = 8,
    mem_per_slot: str = "4G",
    h_rt: str = "04:00:00",
    job_prefix: str = "bclconv",
    project: str | None = None,
    lock_outputs: bool = True,
    cli_bin: str | None = None,
) -> dict[str, Path]:
    """Write ready-to-submit UW GS SGE scripts: 00_probe.sge, 01_bclconvert.sge, and submit.sh."""
    bcl_path = Path(bcl_dir).resolve()
    sheet_path = Path(sample_sheet).resolve()
    demux_path = Path(demux_dir).resolve()
    sge_dir = Path(output_dir).resolve() if output_dir is not None else (demux_path / "sge_jobs")
    sge_dir.mkdir(parents=True, exist_ok=True)

    log_dir = sge_dir / "logs"
    proj_line = f"#$ -P {project}\n" if project else ""
    cmd = cli_bin or _default_cli_cmd()
    mod_block = _module_load_snippet(bcl_convert_module)

    # 1. Optional lightweight 1-tile probe job (never run on nexus3 login node)
    probe_script = sge_dir / "00_probe.sge"
    probe_json = sge_dir / "probe_result.json"
    probe_script.write_text(
        f"""#!/usr/bin/env bash
#$ -S /bin/bash
#$ -N {job_prefix}_probe
{proj_line}#$ -pe serial 2
#$ -l mfree=4G
#$ -l h_rt=00:20:00
#$ -cwd
#$ -j y
#$ -o {log_dir}/probe.$JOB_ID.log

set -euo pipefail
mkdir -p "{log_dir}"
export XDG_CACHE_HOME="${{TMPDIR:-/tmp}}/xdg_cache"
export MPLCONFIGDIR="${{TMPDIR:-/tmp}}/mpl_cache"

{mod_block}

{cmd} probe "{bcl_path}" \\
  --sheet "{sheet_path}" \\
  --threads 2 \\
  --json-out "{probe_json}"
""",
        encoding="utf-8",
    )

    # 2. Full bcl-convert demux + QC + verify + catalog job
    run_flags = [
        f'--sheet "{sheet_path}"',
        f'--out-dir "{demux_path}"',
        f"--threads {cpus}",
    ]
    if pooling_sheet is not None:
        run_flags.append(f'--pooling-sheet "{Path(pooling_sheet).resolve()}"')
    if operator:
        run_flags.append(f'--operator "{operator}"')
    if sheet_source:
        run_flags.append(f'--sheet-source "{sheet_source}"')
    if lock_outputs:
        run_flags.append("--lock")
    run_flags_str = " \\\n  ".join(run_flags)

    catalog_line = ""
    if illumina_root is not None:
        catalog_line = f'\n{cmd} catalog "{Path(illumina_root).resolve()}"\n'

    demux_script = sge_dir / "01_bclconvert.sge"
    demux_script.write_text(
        f"""#!/usr/bin/env bash
#$ -S /bin/bash
#$ -N {job_prefix}_demux
{proj_line}#$ -pe serial {cpus}
#$ -l mfree={mem_per_slot}
#$ -l h_rt={h_rt}
#$ -cwd
#$ -j y
#$ -o {log_dir}/demux.$JOB_ID.log

set -euo pipefail
mkdir -p "{log_dir}"
export XDG_CACHE_HOME="${{TMPDIR:-/tmp}}/xdg_cache"
export MPLCONFIGDIR="${{TMPDIR:-/tmp}}/mpl_cache"

{mod_block}

{cmd} run "{bcl_path}" \\
  {run_flags_str}

{cmd} verify "{demux_path}" --strict
{catalog_line}""",
        encoding="utf-8",
    )

    submit_script = sge_dir / "submit.sh"
    submit_script.write_text(
        f"""#!/usr/bin/env bash
set -euo pipefail
export PATH="/opt/sge/bin/lx-amd64:$PATH"
if ! command -v qsub >/dev/null 2>&1 && [ -f /opt/sge/default/common/settings.sh ]; then
  set +u
  # shellcheck disable=SC1091
  source /opt/sge/default/common/settings.sh
  set -u
fi
mkdir -p "{log_dir}"
JID=$(qsub -terse "{demux_script}")
echo "Submitted bcl-convert demux job: $JID"
echo "Monitor with: qstat -j $JID"
""",
        encoding="utf-8",
    )
    submit_script.chmod(0o755)

    return {
        "probe_script": probe_script,
        "demux_script": demux_script,
        "submit_script": submit_script,
    }
