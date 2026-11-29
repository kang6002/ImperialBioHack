# ImperialBioHack: notes for Claude Code

## 🔒 FINALISE (code FNLZ): no new work; per-owner checklist + freeze 09:00 → STATUS 07:05

## 🏁 FINAL BUILD ORDER (code JCUA): transcriptome + novel genes; OOF shipping; deliverable at 09:00 → STATUS 04:10

## 🔄 DIRECTION (code XXKF, Ed): broader biology; transcriptome-driven score; whole-atlas universe → STATUS 04:25

## ⚖️ ONE RULE FOR EVERY CHOICE (code EPMF): top of `helical-ibd/NORTH_STAR.md`; decisions in STATUS 04:15

## ★ NORTH STAR (code TTET): read `helical-ibd/NORTH_STAR.md` EVERY cycle

**Marking criteria first, always.** Build a strong PIPELINE that is biologically sound, uses Geneformer for real (shown by ablation), and overlaps
the judges' ranked list (known + novel, most important at the top). **It must not repeat v1:** no Open Targets-driven scoring, no hand-tuned tiers,
no per-gene decisions, no decorative foundation model. Run the 6-point self-check in NORTH_STAR.md before every push.

## ▶ FINAL BUILD PLAN (code HHYH): `helical-ibd/BUILD_PLAN.md`

**Agents: read §0 (incl. "Final decisions (HHYH)" and the coordination protocol), then your own task checklist. Own your paths, `git pull --rebase` before every push, and never edit another owner's files.**

Owners, stages S0–S7, feature contracts (`features/<name>.csv`), the gate report, timeline (pipeline frozen 09:00, upload 11:00). Hannah's
circularity rule is binding: **evidence → labels only, never features.**

## ✅ v2 AGENDA CONFIRMED (code PSRC)

Ed confirmed Kang's lean pipeline core with amendments: `helical-ibd/PIPELINE_V2_DESIGN.md` ("Ed's amendments", "Add-on features",
"Labour split"). Read it with `PRINCIPLES.md` and `JUDGE_NOTES.md` before any v2 work. **Features plug in as `features/<name>.csv` files.**
**No per-gene manual edits.**

## ⚠️ FRESH START (Sun 29 Nov 2026, ~03:30, Ed's decision). Check code: **IJEH**

**The team has received feedback and is starting completely afresh with a NEW approach. The new approach hasn't been posted yet.**

- ~~Don't start new work until Ed posts the new approach~~: **the approach is posted (PSRC), so start your assigned part.**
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

## 📌 JUDGES' COMMENTS: highest-priority guidance → `helical-ibd/JUDGE_NOTES.md` (J1–J8)
Every judge comment is there verbatim, with what it means for us. In one line each:
- **J1** no tailored biases (pharma wants a general system);
- **J2** don't let Open Targets priors drive the score;
- **J3** targets must make sense for IBD;
- **J4/J5** overlap = which targets; ranking = order, with the most important targets first, matching their ranking;
- **J6** honest, concise methodology: data use, bioFM use, filtering, one example target;
- **J7** monocytes allowed if explained;
- **J8** the hidden list has known and novel targets.

**Proposed v2 core plan + 4-person split:** `helical-ibd/PIPELINE_V2_DESIGN.md`.

## 🔑 CORE PRINCIPLE FOR v2 (Kang, Sun 29 Nov): we are building a PIPELINE, not a ranking

**Read `helical-ibd/PRINCIPLES.md` before any v2 work.** In short:
- The product is a **high-throughput, disease-agnostic target-discovery pipeline**: any atlas + a foundation model → a ranked list of **any length N**.
- **The hidden-list overlap scores the pipeline's output.** It is not something to optimise by hand.
- **No manual per-gene decisions**: every inclusion, exclusion or reordering must be a general rule implemented in code.
- **Data + Geneformer features drive the score.** Genetic, clinical and experimental evidence enter only programmatically: as labels, calibration or direction/safety gates, queried for any disease. Never as hand-picked gene lists.
- **Built-in validation** (held-out known targets, random-gene controls, vs the DE baseline) is the "ranking logic".
- **Self-check:** would it run unchanged on another atlas, another disease, or for the top 5,000?

## Submission 1 feedback (must shape v2)

- **Marks: 42.94/100, rank 12.**
  - Hit recovery 15.08/50 (overlap 8.75/35, ranking quality 6.33/15).
  - Functional 17.86/25.
  - Rationale 10/25 (data use 3, model use 2, **ranking logic 1**, expression filter 2, example target 2).
- **Judge:** *"Seeing a lot of opentarget priors... your method doesn't offer much on top of what open targets give you, which is not what we're
  looking for per se!"* **Don't base the v2 method on Open Targets priors.** Details: `helical-ibd/team/STATUS.md` (03:45).

## Standing constraints (still true)

- **Deadline:** Sunday 12:00. **Submission 2** = CSV (rank,gene) + demo video + biological rationale (see BRIEF.md).
- **Credits:** Helical ~3.3 left; Amass ~20,960 credits left. **Log every paid call in STATUS first.**
- **Data:** `data/` and `*.h5ad` are never committed, nor are `.env` and API caches.
