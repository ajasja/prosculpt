# Agent instructions for Prosculpt

This file is for AI coding agents (Claude Code, Codex, Copilot, Gemini CLI, Cursor, etc.).

## Skills

This repository ships an [Agent Skill](https://agentskills.io) that teaches agents how to
prepare inputs, write configs, and run Prosculpt design jobs on Slurm:

- **`prosculpt`**: [`.agents/skills/prosculpt/SKILL.md`](.agents/skills/prosculpt/SKILL.md)
  - `references/`: design-mode YAML templates, PDB preparation rules, Slurm and prediction-backend guidance
  - `scripts/prepare_pdb.py`: stdlib-only PDB inspection, cleaning and hotspot finder

When a task involves designing proteins with Prosculpt, writing or debugging a Prosculpt
YAML config, preparing an input PDB, or submitting jobs via `slurm_runner.py`, read that
`SKILL.md` first and follow it. If your agent supports skills natively it should discover
it automatically.

Resolve paths in the skill this way:
- `<PROSCULPT_DIR>` is the root of this repository (or of the cluster's Prosculpt install).
- `scripts/prepare_pdb.py` in the skill means `.agents/skills/prosculpt/scripts/prepare_pdb.py`,
  not the repository's top-level `scripts/` folder.
