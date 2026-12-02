# m1-fragility

Seismic fragility of the GMT primary mirror (M1): the probability that M1 fails during the
50-year life of the telescope. Two failure modes are studied:

- **Glass stress**: equivalent-stress / time-to-failure analysis (cumulative damage).
- **Static-support displacement**: the mirror moves relative to the cell beyond the
  static-support stroke (non-cumulative: one exceedance is a failure).

Both combine simulations of the telescope under recorded earthquakes, scaled to a few
intensity levels (*stripes*), with the site hazard curve (AECOM, Addendum 2, Jan 2020).

## Where to start

| Topic | Go to |
|---|---|
| Displacement fragility, **new Seismic Tool** (current work) | [`disp_fragility/README.md`](disp_fragility/README.md): method, user guide, how to add data |
| Latest displacement results (slides) | [`disp_fragility/slides/m1disp_newtool_results.pdf`](disp_fragility/slides/m1disp_newtool_results.pdf) |
| Displacement background, decisions, open items | [`disp_fragility/M1_Displacement_Fragility_Dev_Context.md`](disp_fragility/M1_Displacement_Fragility_Dev_Context.md) |
| Load-case design for the new-tool runs | [`seismic_load_design/`](seismic_load_design/) (`M1_fragility_load_design_draft.md`, `M1_Seismic_Load_Plan.pdf`) |
| Stress fragility method and report | [`M1StressFragilityImpl_RRO_doc/`](M1StressFragilityImpl_RRO_doc/) (GMT-DOC-06175) |
| AI review of the fragility analysis (Oct 2026) | `m1_fragility_review.pdf` (findings C1–C4, M1–M5: proposals until accepted) |

## Contents

| Path | What it is | Tool / data |
|---|---|---|
| `disp_fragility/` | displacement fragility pipeline: adapters, analysis core, tests, drivers, slides | new tool (seismic-rs `ata-run`) + old-tool regression |
| `post_process_s13_m1disp.m` | **reference script** for the displacement method (S13 + S12 cases 1–6); its results are the regression values of the new pipeline | old tool, 2018 CMS records |
| `post_process_s91_stress.m`, `post_process_s97_stress.m` | stress fragility worked examples (Monte Carlo on equivalent stress) | old tool; S91 linear supports (regression reference only), S97 |
| `earthquake_MonteCarlo.m` | Monte Carlo of earthquake lifetimes with equivalent-time accumulation (stress) | — |
| `eqstress_data/` | equivalent-stress statistics per return period (`eq_stress_S91.mat`, `eq_stress_S97.mat`) | old tool |
| `M1StressFragilityImpl_RRO_doc/` | stress fragility report figures and helper scripts (hazard conditioning, spectra) | — |
| `seismic_load_design/` | load-design notes and briefs for the new-tool campaigns (stripes, records, run sets) | — |

## Ground rules

- **Do not mix datasets.** Old-tool runs (S12/S13, S91, S97) and new-tool runs are never
  combined as physical results. The old ones are used only for regression of the methods.
- **Verification before validation.** Known-answer tests and convergence checks pass before
  any result is compared or reported (`disp_fragility/tests/test_m1disp_core.m` for
  displacement).
- **Monte Carlo is a verification tool** for the displacement limit state. The primary result
  is the hazard convolution, which is exact for a non-cumulative limit state.
- Base MATLAB only (no toolboxes). Units: mm, s, yr, g; psi for stress.
- Cite GMT documents by number and section/table/slide. AECOM Addendum 2, Table 4-1
  (T = 0.1 s) gives the stripe return periods: OLE (Sa 0.455 g) 100 yr, SLE (Sa 1.537 g) 2,475 yr.

## Data access

New-tool runs are in the S3 bucket `gmto.seismic` (`runs/<export>/<campaign>/<record>/`,
records in `records/`). Mount it read-only with a capped cache:

```bash
mount-s3 gmto.seismic ~/mnt --cache ~/.s3-cache --max-cache-size 20000
```

See the bucket's `README.md` and `disp_fragility/README.md` (section *Data*) for the file
formats.
