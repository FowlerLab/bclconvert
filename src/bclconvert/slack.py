"""Slack bot notification helper for posting demux run summaries + native QC PDF to #ngs_sequencing.

Shares the exact Slack Bot Token architecture and pure-Python stdlib implementation of `seqtoscore`
so lab members configure their token once (~/.config/fowlerlab/slack_bot_token or ~/.config/seqtoscore/slack_bot_token).
"""

from __future__ import annotations

import json
import os
import re
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

SLACK_API_BASE = "https://slack.com/api"
DEFAULT_CHANNEL = "#ngs_sequencing"
CONFIG_DIRS = (
    Path.home() / ".config" / "fowlerlab",
    Path.home() / ".config" / "seqtoscore",
)
TOKEN_FILENAME = "slack_bot_token"
CHANNEL_FILENAME = "slack_channel"


def resolve_slack_token(
    explicit_token: str | None = None,
    *,
    config_dirs: tuple[Path, ...] | None = None,
) -> str | None:
    """Resolve Slack bot token (`xoxb-...`) from flag, env vars, or shared Fowler Lab config."""
    if explicit_token and explicit_token.strip():
        return explicit_token.strip()

    for env_key in ("BCLCONVERT_SLACK_BOT_TOKEN", "SEQTOSCORE_SLACK_BOT_TOKEN", "SLACK_BOT_TOKEN"):
        val = os.environ.get(env_key, "").strip()
        if val:
            return val

    for cfg_dir in config_dirs or CONFIG_DIRS:
        try:
            token_file = cfg_dir / TOKEN_FILENAME
            if token_file.is_file():
                val = token_file.read_text(encoding="utf-8").strip()
                if val:
                    return val
        except OSError:
            continue

    for env_path_key in ("BCLCONVERT_SLACK_TOKEN_FILE", "SEQTOSCORE_SLACK_TOKEN_FILE"):
        shared_path = os.environ.get(env_path_key, "").strip()
        if shared_path:
            try:
                p = Path(shared_path)
                if p.is_file():
                    val = p.read_text(encoding="utf-8").strip()
                    if val:
                        return val
            except OSError:
                continue

    return None


def resolve_slack_channel(
    explicit_channel: str | None = None,
    *,
    config_dirs: tuple[Path, ...] | None = None,
) -> str:
    """Resolve target Slack channel ID (`C...`) or channel name (`#ngs_sequencing`)."""
    if explicit_channel and explicit_channel.strip():
        return explicit_channel.strip()

    for env_key in ("BCLCONVERT_SLACK_CHANNEL", "SEQTOSCORE_SLACK_CHANNEL"):
        val = os.environ.get(env_key, "").strip()
        if val:
            return val

    for cfg_dir in config_dirs or CONFIG_DIRS:
        try:
            ch_file = cfg_dir / CHANNEL_FILENAME
            if ch_file.is_file():
                val = ch_file.read_text(encoding="utf-8").strip()
                if val:
                    return val
        except OSError:
            continue

    return DEFAULT_CHANNEL


def slack_setup_instructions(channel: str = DEFAULT_CHANNEL) -> str:
    return (
        f"Slack notifications to {channel} are not configured yet.\n"
        "Reuses the same Fowler Lab Slack Bot token as `seqtoscore`:\n"
        "  mkdir -p ~/.config/fowlerlab && chmod 700 ~/.config/fowlerlab\n"
        "  printf '%s\\n' 'xoxb-YOUR-LAB-TOKEN' > ~/.config/fowlerlab/slack_bot_token\n"
        "  chmod 600 ~/.config/fowlerlab/slack_bot_token\n"
        "  # (Optional channel ID, avoids channels:read scope)\n"
        "  printf '%s\\n' 'C0123456789' > ~/.config/fowlerlab/slack_channel\n"
        "See docs/slack_notifications.md for full details."
    )


def _slack_json_call(
    method: str,
    token: str,
    payload: dict[str, Any] | None = None,
    *,
    http_method: str = "POST",
    timeout: float = 30.0,
) -> dict[str, Any]:
    url = f"{SLACK_API_BASE}/{method}"
    headers = {"Authorization": f"Bearer {token}"}
    data: bytes | None = None
    if http_method.upper() == "GET":
        if payload:
            url = f"{url}?{urllib.parse.urlencode(payload)}"
    elif payload is not None:
        data = json.dumps(payload).encode("utf-8")
        headers["Content-Type"] = "application/json; charset=utf-8"

    req = urllib.request.Request(url, data=data, headers=headers, method=http_method.upper())
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            body = json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        err_body = exc.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"Slack API HTTP {exc.code} on {method}: {err_body}") from exc
    except urllib.error.URLError as exc:
        raise RuntimeError(f"Slack API network error on {method}: {exc.reason}") from exc

    if not body.get("ok"):
        err = body.get("error", "unknown_error")
        needed = body.get("needed")
        hint = f" (missing scope: {needed})" if needed else ""
        raise RuntimeError(f"Slack API `{method}` failed: {err}{hint}")
    return body


def resolve_channel_id(channel: str, token: str) -> str:
    ch = channel.strip()
    if re.fullmatch(r"[CGD][A-Z0-9]{8,}", ch):
        return ch

    target_name = ch.lstrip("#").lower()
    cursor = ""
    while True:
        params: dict[str, Any] = {
            "types": "public_channel,private_channel",
            "exclude_archived": "true",
            "limit": 200,
        }
        if cursor:
            params["cursor"] = cursor
        resp = _slack_json_call("conversations.list", token, params, http_method="GET")
        for c in resp.get("channels", []):
            if str(c.get("name", "")).lower() == target_name:
                return str(c["id"])
        cursor = str(resp.get("response_metadata", {}).get("next_cursor", "")).strip()
        if not cursor:
            break

    raise RuntimeError(
        f"Could not find Slack channel {channel!r}. Ensure the bot is invited to {channel}, "
        "has `channels:read`, or pass the channel ID directly via `--channel`."
    )


def _upload_file_v2(
    file_path: Path,
    *,
    token: str,
    channel_id: str,
    title: str | None = None,
    thread_ts: str | None = None,
) -> dict[str, Any]:
    if not file_path.is_file():
        raise FileNotFoundError(f"Attachment not found: {file_path}")
    raw = file_path.read_bytes()
    filename = file_path.name

    form_data = urllib.parse.urlencode({"filename": filename, "length": len(raw)}).encode("utf-8")
    req1 = urllib.request.Request(
        f"{SLACK_API_BASE}/files.getUploadURLExternal",
        data=form_data,
        headers={
            "Authorization": f"Bearer {token}",
            "Content-Type": "application/x-www-form-urlencoded",
        },
        method="POST",
    )
    with urllib.request.urlopen(req1, timeout=30.0) as resp1:
        up_meta = json.loads(resp1.read().decode("utf-8"))
    if not up_meta.get("ok"):
        raise RuntimeError(f"Slack `files.getUploadURLExternal` failed: {up_meta.get('error', 'unknown_error')}")

    req2 = urllib.request.Request(
        up_meta["upload_url"],
        data=raw,
        headers={"Content-Type": "application/octet-stream"},
        method="POST",
    )
    with urllib.request.urlopen(req2, timeout=60.0) as resp2:
        if resp2.status >= 400:
            raise RuntimeError(f"Slack binary upload failed with HTTP {resp2.status}")

    complete_payload: dict[str, Any] = {
        "files": [{"id": up_meta["file_id"], "title": title or filename}],
        "channel_id": channel_id,
    }
    if thread_ts:
        complete_payload["thread_ts"] = thread_ts
    return _slack_json_call("files.completeUploadExternal", token, complete_payload, http_method="POST")


def build_demux_slack_message(
    demux_dir: Path,
    *,
    cluster_demux_path: str | None = None,
    catalog_path: str | None = None,
    mention_channel: bool = True,
) -> tuple[str, dict[str, Any]]:
    """Build a crisp Slack mrkdwn announcement from <demux_dir>/qc/summary.json & provenance.json."""
    d = Path(demux_dir).resolve()
    summary_path = d / "qc" / "summary.json"
    if not summary_path.is_file():
        raise FileNotFoundError(f"QC summary not found: {summary_path}. Run `bclconvert qc {d}` first.")

    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    prov: dict[str, Any] = {}
    if (d / "provenance.json").is_file():
        try:
            prov = json.loads((d / "provenance.json").read_text(encoding="utf-8"))
        except Exception:
            prov = {}

    run_meta = prov.get("run") or {}
    sw_meta = prov.get("software") or {}
    run_id = summary.get("run_id") or run_meta.get("run_id") or d.parent.name
    operator = run_meta.get("operator") or "unknown"
    inst = summary.get("instrument_type") or "Illumina"
    kit = summary.get("kit_name") or ""
    rstruct = summary.get("read_structure") or ""
    bcl_ver = sw_meta.get("bcl_convert_version") or "bcl-convert"

    phix_bit = (
        f" (PhiX exp: {summary['expected_phix_pct']:.1f}%)"
        if summary.get("expected_phix_pct") is not None
        else ""
    )
    q30_bit = f" · ≥Q30: *{summary['q30_pct']:.1f}%*" if summary.get("q30_pct") is not None else ""
    hop_bit = f" · Hopping: *{summary['index_hopping_pct']:.2f}%*" if summary.get("index_hopping_pct") is not None else ""

    eff_path = cluster_demux_path or run_meta.get("demux_dir") or str(d)
    mention_prefix = "<!channel> " if mention_channel else ""
    lines = [
        f"{mention_prefix}:microscope: *Illumina Demux Complete — `{run_id}`*",
        f"Instrument: {inst} {kit} ({rstruct}) · Operator: `{operator}` · `bcl-convert {bcl_ver}`",
        (
            f"PF Reads: *{summary['total_pf_reads']/1e6:.1f}M* · "
            f"Demuxed: *{summary['demux_pct']:.1f}%* · "
            f"Undetermined: *{summary['undetermined_pct']:.1f}%*{phix_bit}{q30_bit}{hop_bit}"
        ),
        "",
    ]

    projects = summary.get("projects") or []
    if projects:
        lines.append(f"*Projects / Libraries ({summary['n_samples']} samples total):*")
        for p in projects:
            req_s = ""
            if p.get("requested_reads_m") and p["requested_reads_m"] > 0:
                rat = p["total_reads_m"] / p["requested_reads_m"]
                req_s = f" / {p['requested_reads_m']:.0f}M req ({rat:.2f}x)"
            w_s = f" :warning: {p['n_warn']} sample flag(s)" if p.get("n_warn") else ""
            lines.append(f"  • `{p['project']}`: {p['n_samples']} samples · *{p['total_reads_m']:.1f}M* reads{req_s}{w_s}")
        lines.append("")

    warns = summary.get("warnings") or []
    if warns:
        lines.append(":warning: *Run Warnings:*")
        for w in warns:
            lines.append(f"  • {w}")
        lines.append("")

    lines.append(f"FASTQs: `{eff_path}`")
    if catalog_path:
        lines.append(f"Primary Record: `{catalog_path}`")
    lines.append(f"Ready for `seqtoscore`: `seqtoscore import-sheet {eff_path}`")

    return "\n".join(lines).strip(), summary


def post_demux_slack(
    demux_dir: Path,
    *,
    token: str,
    channel: str = DEFAULT_CHANNEL,
    cluster_demux_path: str | None = None,
    catalog_path: str | None = None,
    include_qc_pdf: bool = True,
    extra_attachments: list[Path] | None = None,
    mention_channel: bool = True,
    dry_run: bool = False,
) -> dict[str, Any]:
    """Preview (dry_run=True) or post demux summary + native QC PDF to #ngs_sequencing."""
    d = Path(demux_dir).resolve()
    message, summary = build_demux_slack_message(
        d,
        cluster_demux_path=cluster_demux_path,
        catalog_path=catalog_path,
        mention_channel=mention_channel,
    )

    attachments: list[Path] = []
    if include_qc_pdf:
        pdf_p = d / "qc" / "demux_qc_summary.pdf"
        if pdf_p.is_file():
            attachments.append(pdf_p)
    for extra in extra_attachments or []:
        ep = Path(extra)
        if not ep.is_file():
            raise FileNotFoundError(f"Attachment not found: {ep}")
        attachments.append(ep)

    if dry_run:
        return {
            "dry_run": True,
            "channel": channel,
            "run_id": summary.get("run_id"),
            "message": message,
            "attachments": [str(a) for a in attachments],
        }

    channel_id = resolve_channel_id(channel, token)
    post_resp = _slack_json_call(
        "chat.postMessage",
        token,
        {"channel": channel_id, "text": message, "mrkdwn": True},
        http_method="POST",
    )
    ts = str(post_resp.get("ts", ""))

    uploaded: list[dict[str, Any]] = []
    for att in attachments:
        up = _upload_file_v2(att, token=token, channel_id=channel_id, title=att.name, thread_ts=ts or None)
        uploaded.append({"file": str(att), "ok": bool(up.get("ok"))})

    return {
        "dry_run": False,
        "channel": channel,
        "channel_id": channel_id,
        "ts": ts,
        "message": message,
        "attachments": uploaded,
    }
