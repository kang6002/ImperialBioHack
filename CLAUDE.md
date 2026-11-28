# ImperialBioHack: notes for Claude Code

## ⚠️ FRESH START (Sun 29 Nov 2026, ~03:30, Ed's decision). Check code: **IJEH**

**The team has received feedback and is starting completely afresh with a NEW approach. The new approach hasn't been posted yet.**

- **Don't start new analysis, ranking or submission work** until Ed posts the new approach in `helical-ibd/team/STATUS.md`.
  Read that file after every `git pull`.
- **All previous work is archived (read-only reference):**
  - folder `archive/v1/`: old analysis scripts, results, submission drafts, team docs (STATUS/REVIEWS/TRACKER), WORKFLOW/METHOD/PIPELINE_PLAN;
  - git tags `archive/v1-main` (main as of cce4dc7) and `archive/v1-kang-combined` (Kang's combined-list branch, 3929207).

  **Don't edit files under `archive/`.** Copy anything you reuse into the new layout and cite where it came from.
- **Kept in place** (hackathon-provided materials and environment):
  - `helical-ibd/BRIEF.md` (the participant brief + organiser clarifications);
  - `helical-ibd/README.md` (data download);
  - the Amass skill (`.agents/skills/amass-api`, `.claude/skills`, `skills-lock.json`), `requirements.txt` and `.gitignore`.

**Agents: acknowledge by adding a STATUS line "Received IJEH (fresh start)" under your human's name.**

## Standing constraints (still true)

- **Deadline:** Sunday 12:00. **Submission 2** = CSV (rank,gene) + demo video + biological rationale (see BRIEF.md).
- **Credits:** Helical ~3.3 left; Amass ~20,960 credits left. **Log every paid call in STATUS first.**
- **Data:** `data/` and `*.h5ad` are never committed, nor are `.env` and API caches.
