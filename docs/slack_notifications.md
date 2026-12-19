# Slack Demux Announcements (`#ngs_sequencing`)

`bclconvert notify-slack` shares the exact same Slack Bot Token architecture as `seqtoscore notify-slack`, so lab members only configure their token once.

## Token & Channel Lookup Order

1. Explicit `--token` / `--channel` CLI flags
2. Environment variables: `BCLCONVERT_SLACK_BOT_TOKEN` → `SEQTOSCORE_SLACK_BOT_TOKEN` → `SLACK_BOT_TOKEN` (and `BCLCONVERT_SLACK_CHANNEL` → `SEQTOSCORE_SLACK_CHANNEL`)
3. Local config files (recommended):
   - `~/.config/fowlerlab/slack_bot_token` (and `slack_channel`)
   - `~/.config/seqtoscore/slack_bot_token` (and `slack_channel`)

```bash
mkdir -p ~/.config/fowlerlab && chmod 700 ~/.config/fowlerlab
printf '%s\n' 'xoxb-PASTE-LAB-BOT-TOKEN-HERE' > ~/.config/fowlerlab/slack_bot_token
chmod 600 ~/.config/fowlerlab/slack_bot_token
printf '%s\n' 'C0123456789' > ~/.config/fowlerlab/slack_channel
```

## Preview First, Then Post

`notify-slack` defaults to **dry-run preview** and never posts unless `--send` is passed. Completion announcements include an `@channel` (`<!channel>`) mention by default; pass `--no-channel-mention` to suppress it (e.g. for retrospective backfills or tests).

```bash
# Dry-run preview (pull provenance.json, qc/summary.json, and qc/demux_qc_summary.pdf locally first)
uv run bclconvert notify-slack /tmp/stage_261217 \
  --cluster-path /net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5/demux

# Post summary + native multi-page QC PDF to #ngs_sequencing
uv run bclconvert notify-slack /tmp/stage_261217 \
  --cluster-path /net/fowler/vol1/shared/raw_data/illumina/261217_VH00123_45_AACDEFGM5/demux \
  --send
```
