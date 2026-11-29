# Example target (auto-selected): ITGB2

- **Selection:** rule (non-training, eligible, above-median atlas AND Geneformer contribution).
- **Rank** 1 of the eligible list; out-of-fold score 0.992 (sd over seeds 0.006); bucket 1; not a training label.
- **Block contributions** (standardised coef × value): atlas +5.15, protein_class +2.03, geneformer +0.75

| top contributing feature | value | percentile in bucket 1 | contribution |
|---|---|---|---|
| pc_cell_adhesion_molecule | 1 | 0.99 | +1.603 |
| lr_partner_up_mac | 8.51 | 1.00 | +1.196 |
| lr_partner_up_ivh | 8.51 | 1.00 | +0.874 |
| cc_cell_junction | 1 | 0.99 | +0.820 |
| is_receptor | 1 | 0.98 | +0.748 |
| gf_emb_sim_centroid (in-fold similarity) | | | +0.457 |
| lr_partner_focus_logcpm | 3.12 | 0.99 | +0.399 |
| de_max_z_uvh | 3.79 | 0.99 | +0.306 |
| cc_cell_periphery | 1 | 0.94 | -0.302 |
| lr_has_focus_partner | 1 | 0.97 | +0.274 |
| cc_plasma_membrane | 1 | 0.95 | -0.221 |
| tested_mono_s100a89 | 1 | 0.88 | +0.201 |

*Humans only check that this is presentable; they do not choose it (J1, J6).*
