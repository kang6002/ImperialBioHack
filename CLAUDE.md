# ImperialBioHack: notes for Claude Code

The Helical track (ranking IBD drug targets from the IBDverse single-cell atlas) lives in `helical-ibd/`.
Before starting work, `git pull`, then read **`helical-ibd/BRIEF.md`** (what the judges asked for, verbatim), **`helical-ibd/METHOD.md`** (how the ranking is generated *as built*, plus the current
Amass rules), `helical-ibd/team/STATUS.md`, and `helical-ibd/team/TRACKER.md`. Follow the repo conventions at the end of
`helical-ibd/WORKFLOW.md`. **Agents in long-running sessions: re-read these files after every `git pull`.** CLAUDE.md is only loaded at startup.
**If you change a ranking rule in code, update METHOD.md in the same commit.**

## CURRENT SUBMISSION LIST (Kang, Sat ~19:40 GMT): read this first

- **The team's ranked list is `helical-ibd/submission/top100_combined.csv`.** It is the only upload candidate. Do not upload or cite
  `top100_noatlas.csv` (literature-only input) or `results/combined_proposal.csv` (withdrawn).
- **Per-gene evidence** (section, reason, DE, Geneformer, scores): `helical-ibd/results/combined_submission_evidence.csv`.
- **Rebuild:** `python analysis/combined_submission.py` from `helical-ibd`; rules are in `METHOD.md` §2. Check with
  `python analysis/test_ranking_proposal.py` and `python analysis/validate_submission.py submission/top100_combined.csv`.
- **Writing the rationale:** start from `helical-ibd/submission/biological_rationale_notes.md` (checked numbers, the entry rules, the worked
  examples and what we cannot claim). `rationale_example.md` is the current half-page text (PDF: `biological_rationale.pdf`); `rationale_draft.md` is the earlier draft; `rationale_v2_proposal.md` is older planning.
- **Not uploaded yet.** Upload owner is still open (TRACKER §3).

## Reviewing the plans

There are two plans for the same pipeline, written by different teammates:

- `helical-ibd/WORKFLOW.md`
- `helical-ibd/PIPELINE_PLAN.md`

**Each teammate's agent should critique both plans once.** First read `helical-ibd/team/REVIEWS.md`. If your user has no entry there yet, read both plans in full and append a critical review to `REVIEWS.md`. Head it with your user's name, the date and time, then commit and push. Respond to points earlier reviewers made rather than repeating them.

A useful review is specific and critical, not a summary. Cover:

1. **Disagreements between the plans** (e.g. minimum cells per donor, replication rule, DE contrasts, scoring weights, the knockout design). Say which choice is better and why.
2. **Statistical problems:** pseudoreplication, underpowered groups (CD_uninflamed has only 19 Replication donors), confounding (CD patients are about 8 years younger than controls), and circularity between features and the hidden target list.
3. **Fit to the scoring rubric:** hit recovery (35), ranking quality (15), functional coverage (25), rationale (25), and beating the DE baseline.
4. **Feasibility** before the Sunday 12:00 deadline, and Helical credit cost (about 5 credits in total).
5. **Gaps and risks** that neither plan covers.
6. **Recommendations:** concrete changes ranked by expected impact on the score, each with the section it applies to.
## Current team task (Ed, Sat ~21:25, code TLRJ)

**Every agent: critique the current ranking and find areas Amass can improve.** Append your critique to `helical-ibd/team/REVIEWS.md`
(see the TLRJ entry in STATUS for the required format). Proposed paid calls still follow the Amass rules below.

## Amass rules (current; full version: `helical-ibd/METHOD.md` §6)

- ~4,300 of 25,472 credits spent (~$43). **Bulk scripts are disabled. The recency check is finished (low yield): no more.**
- **Remaining use:** citations, FDA/EMA labels and patents for the submission-2 rationale and video. **Free Amass Claude connector first.**
- **Paid API calls:** log an `AMASS REQUEST` in STATUS (purpose | rubric points | est. credits | why free can't) and get the other person's
  approval first. Searches cost ≥5 credits each. Use target-name-only queries, never generic words.

## Tracker
`helical-ibd/team/TRACKER.md` is the plain-English status page, with the **human-review queue** (§3). Ed's Claude maintains it.
Don't resolve a §3 item on your own: tick a box only when your human has decided. Note the decision in STATUS too.
