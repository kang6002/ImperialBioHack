# ImperialBioHack: notes for Claude Code

The Helical track (ranking IBD drug targets from the IBDverse single-cell atlas) lives in `helical-ibd/`.
Before starting work, `git pull`, then read `helical-ibd/team/STATUS.md` and follow the repo conventions at the end of `helical-ibd/WORKFLOW.md`.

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
## Amass: main pipeline, every call gated (Ed's decision, Sat 28 Nov ~18:25)

Amass stays our **main evidence pipeline**: clinical trials, drugs, regulatory records and literature, with citations.
Credits are scarce: ~21,300 left of 25,472, after ~$41 was lost to a search bug. So **every Amass call is critiqued harshly
before it runs.** Follow the "Amass spend gate" in `helical-ibd/WORKFLOW.md` (Step 2B). Never make bulk Amass calls without
an approved request logged in `helical-ibd/team/STATUS.md`.
