# Example target (auto-selected): CCR1

- **Selection:** rule (non-training, eligible, above-median atlas AND Geneformer contribution).
- **Rank** 3 of the eligible list; out-of-fold score 0.986 (sd over seeds 0.006); bucket 1; not a training label.
- **Block contributions** (standardised coef × value): atlas +4.09, protein_class +1.19, geneformer +0.59

| top contributing feature | value | percentile in bucket 1 | contribution |
|---|---|---|---|
| pc_cell_adhesion_molecule | 1 | 0.99 | +1.371 |
| is_receptor | 1 | 0.98 | +0.799 |
| lr_partner_up_mac | 5.09 | 0.99 | +0.752 |
| lr_partner_up_ivh | 6.06 | 0.99 | +0.671 |
| gf_emb_sim_centroid (in-fold similarity) | | | +0.525 |
| lr_partner_focus_logcpm | 3.35 | 0.99 | +0.504 |
| lr_n_partners_focus | 2.3 | 0.99 | +0.473 |
| cc_cell_periphery | 1 | 0.94 | -0.298 |
| de_n_rep | 2 | 0.95 | -0.281 |
| de_max_z_uvh | 2.34 | 0.93 | +0.257 |
| cc_plasma_membrane | 1 | 0.95 | -0.229 |
| axis_rho_mac_cd163hi | 0.374 | 0.97 | +0.192 |

*Humans only check that this is presentable; they do not choose it (J1, J6).*
