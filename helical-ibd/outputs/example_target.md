# Example target (auto-selected): LILRB2

- **Selection:** rule (non-training, eligible, above-median atlas AND Geneformer contribution).
- **Rank** 7 of the top 100; score 0.981 (sd over seeds 0.013); bucket 1; not a training label.
- **Block contributions** (standardised coef × value): atlas +5.25, geneformer +0.93

| top contributing feature | value | percentile in bucket 1 | contribution |
|---|---|---|---|
| lr_partner_focus_logcpm | 4.11 | 1.00 | +1.580 |
| gf_emb_sim_centroid (in-fold similarity) | | | +1.079 |
| lr_partner_up_mac | 6.58 | 1.00 | +1.050 |
| lr_partner_up_ivh | 6.58 | 0.99 | +0.839 |
| lr_has_focus_partner | 1 | 0.97 | +0.468 |
| lr_partner_up_fib | 6.33 | 1.00 | +0.424 |
| axis_rho_mono_sod2 | 0.225 | 0.95 | -0.415 |
| axis_rho_mac_itga4 | 0.664 | 1.00 | +0.394 |
| axis_rho_cd_mac_itga4 | 0.75 | 1.00 | -0.274 |
| tested_mono_s100a89 | 1 | 0.88 | +0.244 |
| pathogenic_logcpm_inflamed | 2.32 | 0.94 | +0.228 |
| de_n_rep | 2 | 0.95 | -0.219 |

*Humans only check that this is presentable; they do not choose it (J1, J6).*
