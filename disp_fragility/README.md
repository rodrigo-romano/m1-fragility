# M1 displacement fragility

Probability that, during the 50-year life of the telescope, at least one earthquake moves
some M1 segment relative to its cell by more than the static-support stroke allows
(lateral or axial). This folder holds the analysis for the **new Seismic Tool** (seismic-rs
`ata-run`). It also holds the regression path to the old-tool reference script
`../post_process_s13_m1disp.m`.

> **Status (4 Dec 2026).** Export `t04d_z60` (zenith angle 60°), 2019 CS records, four
> stripes: OLE (100 yr), OLE×1.87 (454 yr), SLE (2,475 yr), SLE×1.25 (5,156 yr), 62 valid
> runs (SLE 7 diverges at ×1 and ×1.25). Lateral exceedance per event is 3e-3 at 5,156 yr;
> one run (SLE 15 ×1.25) reaches 20.6 mm. With the mean hazard curve the 50-year probability
> lies between 0.0007% and 0.97%, decided by events rarer than the last stripe. With AECOM's
> 95th fractile the conservative bound is 1.6% (bounding ×1.3: 2.3%). An updated model is
> expected; the stripes will be rerun with SLE×1.36 or ×1.6 in place of ×1.25 (see
> [Next run set](#next-run-set)). Slides:
> [`slides/m1disp_newtool_results.pdf`](slides/m1disp_newtool_results.pdf). Results are
> preliminary: the load set is incomplete (see [Limitations](#limitations-of-the-current-results)).

Background, decisions and open items are in
[`M1_Displacement_Fragility_Dev_Context.md`](M1_Displacement_Fragility_Dev_Context.md); read
it before changing the analysis.

---

## Contents

1. [Quick start](#quick-start)
2. [Folder layout](#folder-layout)
3. [Method](#method)
4. [Data: from ata-run output to the run table](#data-from-ata-run-output-to-the-run-table)
5. [Settings](#settings-opt)
6. [Adding new data](#adding-new-data)
7. [Verification](#verification)
8. [Outputs and how to read them](#outputs-and-how-to-read-them)
9. [Limitations of the current results](#limitations-of-the-current-results)
10. [Rules for working on this code](#rules-for-working-on-this-code)
11. [Troubleshooting](#troubleshooting)

---

## Quick start

**Requirements**

- Base MATLAB (tested on R2022b; R2016b or later). No toolboxes.
- To extract new runs only: the S3 bucket `gmto.seismic` mounted at `~/mnt`, with a capped
  cache (an uncapped cache once filled the disk):
  ```bash
  mount-s3 gmto.seismic ~/mnt --cache ~/.s3-cache --max-cache-size 20000
  ```
  The node-coordinate file `LoadspreaderActuatorInfo_20260519_withclocking_no_act_if_no_damp.xlsx`
  is also needed (path set in the extraction driver).
- For the regression test: the old-tool peaks files in
  `/home/rromano/Workspace/seismic-tool/Results/S12_S13/`.
- For `tools/record_props.py`: Python 3 with numpy and scipy.
- For the slides: pdflatex with beamer and pgf/TikZ (Ubuntu: `texlive-latex-recommended`,
  `texlive-pictures`).

**Reproduce the current results** (from MATLAB, in `disp_fragility/`):

```matlab
extract_m1disp_t04d_z60_2019cs      % x1 stripes; step B only (do_extract = false): rebuild the study file, seconds
extract_m1disp_t04d_z60_2019cs_scaled  % OLEx1.87, SLEx1.25 (set do_extract = false to skip step A)
post_process_newtool_m1disp         % fragility, report, verification, figures -> data/, figures/newtool/
tests/test_m1disp_core              % regression + verification of the core (must print PASS)
slides/make_slide_figures           % slide-only figures -> slides/figs/ (core figures come from figures/newtool/)
```

Then, for the slides: `cd slides && pdflatex m1disp_newtool_results && pdflatex m1disp_newtool_results`.

Extracting from S3 (step A) takes 1–4 h for 32 runs, limited by the network. It resumes
where it stopped: set `do_extract = true` in the driver. Runs already extracted are skipped.

---

## Folder layout

```
disp_fragility/
  README.md                              this file
  M1_Displacement_Fragility_Dev_Context.md   background, decisions, open items, reference values (§7)
  extract_m1disp_t04d_z60_2019cs.m       driver: S3 runs -> per-run peaks -> study file (one per export/run set)
  extract_m1disp_t04d_z60_2019cs_scaled.m  same, scaled stripes OLEx1.87 and SLEx1.25
  post_process_newtool_m1disp.m          driver: study files -> fragility, report, verification, figures
  adapters/                              data in: everything that knows a file format
    read_ata_m1disp.m                    one ata-run run -> M1 peaks per node (chunked reader)
    extract_ata_m1disp.m                 step A: many runs -> data/<set>/m1disp_<campaign>_<record>.mat
    build_m1disp_study.m                 step B: per-run files -> study file (run table + per-node peaks)
    load_runs_newtool.m                  study files -> run table for the core (drops invalid runs)
    load_runs_s12s13.m                   old-tool S12/S13 peaks -> run table (regression only)
    hazard_aecom_t01.m                   AECOM Addendum 2 Table 4-1 hazard curve, T = 0.1 s (mean)
    hazard_rp_shift.m                    stripe RP under a hazard curve shifted in Sa (hazard cases)
  core/                                  analysis: knows only the run table
    m1disp_fragility.m                   cases, stripes, ZA weighting, fragility, hazard convolution
    m1disp_report.m, m1disp_verify.m, m1disp_plots.m
    stripe_stats.m, interp_dem.m, p_exceed.m, hazard_convolution.m, cdf50_analytic.m,
    mc_lifetime_max.m, summary_mm.m, report_test.m, pf_str.m   (verbatim from the reference script)
  tests/
    test_m1disp_core.m                   regression vs dev context §7 + V1-V5
    verify_rust_vs_st_m1disp.m           ata-run vs MATLAB Seismic Tool on the same model (i-mat licence, S3)
  tools/record_props.py                  ground-motion record properties (PGA, duration, Sa) -> CSV
  data/                                  extracted peaks, study files, results, record table
  figures/newtool/                       result figures m1disp_fig1-5 (also used by the slides)
  slides/                                Beamer deck; figs/ holds the slide-only figures
```

Rule of the split: **adapters** know file formats, **core** knows only the run table. A new
output format needs a new adapter, not a change to the core.

---

## Method

Units: mm, s, yr, 1/yr, g. The method is the one of the reference script
`../post_process_s13_m1disp.m` (dev context §5). It is reproduced here for users of the
new-tool pipeline.

### 1. Demand of one run

`u` is the displacement of the mirror relative to the cell at each M1 node, in each segment's
frame (`z` = segment optical axis; negative `z` = towards the static support). **Gap (axial
6 mm, radial 8 mm) and gravity offset are included**: at ZA 60° the mirror rests at about
12.0 mm lateral and 7.8 mm axial (towards the support) before any shaking.

Per run, maxima over time, over the static-support nodes, and over the 7 segments:

| Demand | Definition | Column |
|---|---|---|
| Lateral | max √(u_x² + u_y²) | `d_lat_mm` |
| Axial, towards the support | max (−u_z) | `d_ax_comp_mm` |
| Axial, away from the support (lift-off) | max (+u_z) | `d_ax_lift_mm` |

Taking the maximum over segments defines the system event "any segment exceeds". The segment
and node of each peak, and the per-segment peaks, are kept in the run table
(`d_*_seg`, `d_*_grid`, `d_*_t`, `d_*_seg_mm`) for diagnostics. Actuator-only nodes (Z only)
are kept in the study file but excluded from the demands, which refer to the static-support
stroke.

### 2. Stripe model

A **stripe** is the set of runs at one intensity, identified by its return period RP (e.g.
the 16 SLE records, each scaled to Sa(0.1 s) = 1.537 g, RP = 2,475 yr).

- **One zenith angle in the stripe**: mean `m` and standard deviation `s` of the runs.
- **Several zenith angles** `k`, with weights `w_k` = fraction of time spent at each angle
  (default ZA 0/30/60 → 7/12, 3/12, 2/12; source to confirm): weighted mixture
  `m = Σ w_k μ_k`, `s² = Σ w_k σ_k² + Σ w_k (μ_k − m)²`.
  A stripe missing some angles renormalises the weights of those present (with a warning).
- **Distribution**: the statistics above are computed on X = ln D (lognormal, primary) or
  X = D (normal, sensitivity). For the lognormal, `m` = m_ln and `s` = s_ln are the mean and
  standard deviation of ln D; e^m_ln is the median demand and s_ln is close to the coefficient
  of variation. `P(D > L | stripe) = ½ erfc((ln L − m_ln)/(s_ln √2))`; for the normal, use L, m, s of D.
- Optional `cov_rr`: an assumed extra record-to-record CoV, added in quadrature
  (sensitivity only; 0 by default, since the new stripes contain 16 different records).

**Lognormal or normal?** P(D > L) comes from the upper tail of the fitted distribution (at
the SLE the lateral limit is about 4 standard deviations above the median), where the two
models differ most. The lognormal has a heavier upper tail, so it gives the larger value here
(SLE lateral: 3.8e-5 vs 8.2e-6). Keep the lognormal as primary (conservative here and the
usual choice in seismic fragility) and report the normal as a sensitivity. With 15–16 runs
per stripe the data cannot tell the two shapes apart. The spread matters more than the shape:
scaling s_ln by 0.5 / 1 / 1.5 / 2 gives 1e-15 / 4e-5 / 4e-3 / 0.02 at the SLE.

### 3. Fragility curve

Stripe means and standard deviations are interpolated with pchip in log10(RP), which gives
`P(D > L | RP)` for any RP **between the first and the last stripe**. The parameters are
interpolated, not P itself; the hazard convolution evaluates P at the centre RP_i of each bin.
(With only two stripes, pchip reduces to a straight line in log10(RP).)

*Reading the fragility curve* (Figure 2, and the right panel of the Step 3 slide):
P(D > L | RP) is the probability that **one** earthquake of that return period exceeds the
limit. It rises over many decades because the limit gets closer to the demand in units of
spread: for the lateral limit, 10.5 ln-sd above the median at 454 yr, 4.0 at 2,475 yr and 2.7
at 5,156 yr (median 14.0 → 15.1 mm, spread ×3). Only the top end matters for λ_F: events of
2,475 yr or more are 2% of the events in range but 99% of λ_F. Values far below about 1e-3
come from the fitted tail, not from observed runs; read them as "negligible".

There is **no
extrapolation**: `interp_dem` raises an error outside the stripe range and rejects negative
dispersion. (The old script extrapolated, which made the standard deviation negative beyond
its last stripe.)

### 4. Hazard convolution (primary result)

The annual rate of events at least as strong as a given RP level is λ = 1/RP. The range
[RP_lo, RP_hi] (default: first to last stripe) is split into `nbins` bins; bin *i* has rate
Δλ_i = 1/RP_left − 1/RP_right. The rate of failure-causing events and the 50-year probability are

    λ_F = Σ_i P(D > L | RP_i) Δλ_i
    P50 = 1 − exp(−T λ_F),   T = 50 yr

This is exact for independent (Poisson) events because the displacement limit state is **not
cumulative**: only whether some event exceeds the limit matters. In control terms, λ_F is the
original Poisson process thinned by the probability that each event fails the system. Events
weaker than the first stripe are assumed never to exceed the limit. The demand floor is about
13 mm at ZA 60.

### 5. Tail beyond the last stripe

Events rarer than RP_max occur at rate 1/RP_max, and nothing is known about their demand.
`P50` is therefore always reported as three values:

| Bound | Added to λ_F | Meaning |
|---|---|---|
| tail 0 | 0 | rarer events never fail (optimistic) |
| tail at last stripe | P(D > L \| RP_max) / RP_max | rarer events behave like the last stripe (still optimistic) |
| tail = 1 | 1 / RP_max | every rarer event fails (conservative) |

With RP_max = 5,156 yr (mean hazard) the conservative bound alone is 1 − exp(−50/5156) = 0.97%
(2.0% with RP_max = 2,475 yr). The spread of the three values measures what stripes above
RP_max could change.

### 6. Hazard-curve uncertainty (hazard cases)

The hazard curve enters only through the return period of each stripe; the runs do not change.
AECOM provides mean hazard curves only (Addendum 2, Table 4-1). Epistemic uncertainty is given as
fractile *spectra* at 100 and 2,475 yr (Tables 5-1, 5-2), i.e. fractiles of Sa at a fixed rate.
A variant curve is defined as Sa_var(RP) = f(RP) · Sa_mean(RP), and a stripe at intensity Sa_s
gets the RP that solves f(RP) · Sa_mean(RP) = Sa_s (`hazard_rp_shift`). Each variant is a
separate case (`group_vars` includes `hazard`), with its own fragility, P50 and verification.

| Case (`opt.hazard`) | f | Basis | Stripe RP (yr) |
|---|---|---|---|
| `mean` | 1 | Table 4-1: **the result** (λ_F is linear in the hazard, so the mean curve gives the mean failure rate) | 100, 454, 2,475, 5,156 |
| `95th` | 1.22 at 100 yr, 1.16 at 2,475 yr | AECOM fractile UHS, T = 0.1 s | 65, 281, 1,527, 3,142 |
| `1.3x` | 1.3 | bounding: 95th plus an allowance for what the logic tree omits (rate of Mw > 8.5 between 1/200 and 1/500 yr); also the proxy in `../post_process_s97_stress.m` | 57, 232, 1,117, 2,185 |

For the 95th, f is interpolated in log10(RP) between 100 and 2,475 yr and held constant outside
(AECOM gives nothing else). Lower fractiles (e.g. 5th: 0.74 / 0.70) are not run: they only move
the result away from the target and add nothing to a compliance decision. Report the mean case as the result and the others as a band. AECOM
fractile hazard curves at 0.1 s, if obtained, replace these cases (`hazard_rp_shift` would then
read the stripe RP from the fractile curve instead of applying a factor: a small extension).

### 7. Other outputs

- **Deaggregation**: cumulative share of λ_F versus RP. Shows which intensities cause the
  failures, i.e. where additional runs are worth spending.
- **50-year exceedance curve**: P(D₅₀ > d) = 1 − exp(−50 λ(d)) over a grid of `d`, for the
  three tail assumptions.
- **Lateral OR axial**: the joint behaviour is not modelled, so the system rate is bounded by
  max(λ_lat, λ_ax) ≤ λ ≤ λ_lat + λ_ax (`R(c).union`).

### 8. Monte Carlo: verification only

`mc_lifetime_max` simulates 10⁶ 50-year lives: Poisson arrivals, RP sampled continuously
from the hazard (1/RP = 1/RP_max + u (1/RP_min − 1/RP_max)), demand drawn from the stripe
model, maximum per life. It must reproduce the analytic CDF of the 50-year maximum (test V4),
within a 99.9% DKW band (0.0019 for 10⁶ lives). The 99.9% level keeps chance failures at about
1 in 1,000 per case, which matters as cases multiply (hazard cases, ZAs, configurations); 10⁶
lives keep the band narrow enough to catch a ~0.6% error in the event rate. Run time is negligible.
**It is not a second estimate of the result.** It checks the implementation of the hazard
convolution, which is exact for this limit state.

---

## Data: from ata-run output to the run table

### ata-run files used (per run, `runs/<export>/<campaign>/<record>/`)

| File | Content |
|---|---|
| `nonlinear.f32` | float32, little-endian, row-major; rows = output steps (1 kHz); columns `[t, channels…]` |
| `nonlinear.json` | channel list: connector, element, grid, component (1/2/3 = X/Y/Z), type (force/disp/vel), units |
| `summary.json`, `provenance.json` | run metadata: export, code commit, model, connectors, record |

- M1 connectors per segment *s*: `M1_<s>_Actuator` (Z), `M1_<s>_GapAxl` (Z), `M1_<s>_GapRad` (X, Y).
  Off-axis segments: 170 nodes (112 static support with X/Y/Z, 58 actuator-only with Z).
  Centre segment: 154 nodes (98 + 56). In total 1,174 nodes, 770 of them static-support nodes.
  Node number = `mod(grid, 1e4)` = `NodeNumber` in `LoadspreaderActuatorInfo` (Sheet2 off-axis,
  Sheet1 centre).
- **Which record was run**: `base_acc.manifest.earthquake` (and `provenance.record`).
  `provenance.export.earthquake` is the export's default record, not the one that was run.
- The `force` channels of `nonlinear.json` are the net support force (element force − k·u −
  b·v); `forces.f32` holds element forces. Neither is used for the displacement demands.

### Step A: per-run peaks (`extract_ata_m1disp`)

One `.mat` per run (variable `R`) with `R.meta` (record, campaign, export, code, model,
connectors, record hash, time base, `t_nonfinite`) and `R.seg(k)` (grid, node, DOF flags,
u at t = 0, max/min per DOF with times, lateral peak with time). The run is read once, in
chunks; with `'keep_th', true` the time histories are kept too.

### Step B: study file (`build_m1disp_study`)

`S.runs` is the run table (one row per run), `S.nodes` holds node metadata and coordinates,
`S.pk` the per-node peaks, and `S.info` the definitions. Metadata come from the runs
themselves:

| Column | Source |
|---|---|
| `run_id` | `<export>/<campaign>/<record>` (unique across exports) |
| `za_deg` | parsed from the model name (`model_z60_50hz` → 60) |
| `scale`, `az_deg` | `earthquake.scale`, `earthquake.rotation` of the run |
| `config` | connector file name (`connectors_ms_hbs_ss7pct.json` → `ms_hbs_ss7pct`) |
| `stripe`, `rp_yr` | **from the driver** (`opt.stripe`, `opt.rp_yr`, keyed by campaign) |
| `valid` | `false` if any M1 peak is non-finite (diverged simulation) |

### Run table seen by the core (`load_runs_newtool`)

Concatenates any number of study files, rejects duplicate `run_id`s, and drops invalid runs
with a warning. The core needs only the columns `rp_yr`, `za_deg`, the `opt.group_vars`
columns (default `config`), and the demand columns named in `opt.dirs`.

**Never mix** new-tool and old-tool (S12/S13, S91, S97) runs in one run table.

---

## Settings (`opt`)

Set in `post_process_newtool_m1disp.m`; defaults of `m1disp_fragility` in brackets.

| Field | Current value | Meaning |
|---|---|---|
| `study_files` | `data/m1disp_study_t04d_z60_2019cs.mat`, `…_2019cs_scaled.mat` | study files to combine |
| `dirs` | lateral 20 mm, axial_comp 20.5 mm, axial_lift NaN | demand column, limit (NaN = statistics only), `offset_mm` added to the demand, optional `label` for plots |
| `group_vars` | `["config", "hazard"]` [`"config"`] | one independent result (*case*) per combination; add `"za_deg"` for one result per zenith angle |
| `hazard` | mean, 95th, 1.3x | hazard cases: `name`, `sa_factor` (scalar or values at `rp_ref`), `rp_ref` (yr); see Method §6 |
| `za_weights` | deg [0 30 60], w [7 3 2]/12 | time at each ZA, used when a stripe has several ZAs |
| `model` | `'lognormal'` [`'normal'`] | stripe distribution; `models_sensitivity` reruns with others |
| `cov_rr` | 0 | assumed extra record-to-record CoV (sensitivity) |
| `interp` | `'pchip'` | interpolation in log10 RP |
| `rp_lo`, `rp_hi` | `[]` | hazard range; `[]` = first / last stripe of each case |
| `nbins`, `T_life` | 4000, 50 | bins in the convolution, life (yr) |
| `run_mc`, `mc_Nsim`, `mc_alpha`, `mc_seed` | true, 1e6, 0.001, 20261202 | Monte Carlo verification (V4); `mc_alpha`: DKW band at confidence 1 − alpha [0.05] |
| `fig_dir` | `figures/newtool` | PDF copies of the figures (`''` = screen only) |
| `save_file` | `data/m1disp_fragility_newtool.mat` | saves `opt, R, sens, runs, dropped, ver_ok` |

Working-assumption limits: Damper Peer Review 2022, slide 15. Alternatives are in dev context §2
(e.g. OAD 17 mm per axis, 12 mm axial; axial 14.5 mm compression). To test one, change
`limit_mm` (or add a direction with the same `field` and another `name`).

---

## Adding new data

The pipeline organises everything from the run table. New data need **no change to the core**.

1. **Extract the new runs.** Copy `extract_m1disp_t04d_z60_2019cs.m` to a driver for the new
   set (e.g. `extract_m1disp_t04d_z00_2019cs.m`), and set:
   - `runs_root` (the export folder in the bucket) and `campaigns`;
   - `out_dir` and `study_file` (new names, so that sets do not overwrite each other);
   - `opt.stripe` and **`opt.rp_yr`** for every campaign. RP comes from the record scaling and
     AECOM Addendum 2, Table 4-1 (T = 0.1 s, log-log interpolation). For example, SLE × 1.25
     (1.921 g) → 5,156 yr; OLE × 1.87 (0.851 g) → 454 yr (see
     `../seismic_load_design/`). These are mean-hazard RPs; the hazard cases are derived from
     them in `post_process_newtool_m1disp.m`.
   - Field names of `opt.stripe` and `opt.rp_yr` are `matlab.lang.makeValidName(campaign)`:
     a campaign `sle_short_2019_scale1.25` is written `sle_short_2019_scale1_25`.
   - Run with `do_extract = true`. It resumes after interruptions; check the log for invalid runs.
2. **Add the study file** to `opt.study_files` in `post_process_newtool_m1disp.m` and run it.

What happens automatically:

| New data | Effect |
|---|---|
| Another stripe (same export and configuration) | new point on the fragility curve; hazard range grows to the new first/last stripe |
| A stripe above the last one | narrows the tail bounds (the main open item for displacement) |
| Other zenith angles of the same configuration | runs with the same `rp_yr` are combined with `za_weights`; missing ZAs renormalise with a warning |
| A different support configuration | separate case (own curves and P50), compared on the same plots |
| `group_vars = ["config", "za_deg"]` | one result per zenith angle instead of the weighted combination |

**Points to check when adding data**

- **One RP per campaign**: `rp_yr` is assigned per campaign. If a campaign mixes scale factors
  (e.g. a pilot at ×1.25, ×1.36, ×1.6), split it in the driver, or set `rp_yr` from
  `runs.scale` before calling the core.
- **Stripes across ZAs must have the same `rp_yr` value** to be combined (use the same number
  for the same scaling).
- Runs that are not production stripes (vertical sensitivity, rotated horizontals,
  record-set check) should go in separate study files. Compare them run by run, not through
  the fragility.
- Same records in different sets: `run_id` includes the export, so ZA 0/30/60 runs of the same
  campaign do not collide.
- Folder names may contain dots (`…_scale1.25`): the adapters split paths on `/`, not with
  `fileparts`, which would take `.25` for an extension.
- A run that stopped with `diverged.json` and no `summary.json` is reported as not extracted
  (expected; it is not in the run table).

### Next run set

An updated model is expected, after which all stripes are rerun. Replace SLE×1.25 by a higher
last stripe. The conservative bound, 1 − exp(−50/RP_max), is below 1% when RP_max ≥ 4,975 yr
on the hazard curve in use, i.e. a last stripe at:

| Hazard case | Sa(0.1 s) needed | SLE scale | Bound at SLE×1.36 | Bound at SLE×1.6 |
|---|---|---|---|---|
| mean | 1.90 g | ×1.24 | 0.72% | 0.40% |
| 95th | 2.21 g | ×1.43 | 1.20% | 0.69% |
| 1.3x | 2.47 g | ×1.61 | 1.73% | 1.02% |

SLE×1.6 (Sa = 2.46 g, mean RP 12,574 yr) closes the bound for all cases, provided the model is
valid at that level (validity pilot). For the new stripe set `opt.rp_yr` in the driver from Table
4-1 (e.g. ×1.36: 6,883 yr; ×1.6: 12,574 yr); the hazard cases follow automatically. Rerunning
with a new model means new exports: keep the old results apart (new study files, do not mix
model versions within a fragility).

---

## Verification

Run `tests/test_m1disp_core.m` after **any** change to `core/`. It must print `PASS`.

| Test | What it checks |
|---|---|
| R1–R3 | old-tool S13 + S12(1:6) data through `load_runs_s12s13` + core reproduce the 14 P50 values of dev context §7 (normal, lognormal, cov_rr = 0.10) to 3 decimals, plus stripe means/sd and union bounds |
| V1 | limit below the demand floor: P50 = 1 − exp(−50 (1/RP_lo − 1/RP_hi)) |
| V2 | deterministic demand linear in log10 RP (test input): known crossing |
| V3 | bin convergence, nbins → 2·nbins, relative change ≤ 1e-3 |
| V4 | Monte Carlo, per case: (a) CDF of the 50-yr maximum within the DKW 99.9% band (0.0019 for 10⁶ lives); (b) P50 within 3 standard errors |
| V5 | single-ZA stripe = plain sample mean and std |

`post_process_newtool_m1disp.m` runs V1–V4 on the new data as well (`Verification overall: PASS`).
V4b is uninformative when P50 is very small; V4a is then the meaningful check.

`tests/verify_rust_vs_st_m1disp.m` compares ata-run with the MATLAB Seismic Tool on the same
model: static state at t = 0 to 5e-7 mm, same-record element forces to 1e-6 relative, and peak
displacements within 0.02 mm. Rerun it when the ata-run version or the reader changes.

---

## Outputs and how to read them

`m1disp_report` prints, per case and direction: stripe table, mean/sd/max/median, β (ln
units), P(D > L | stripe), P50 for the three tail assumptions, the share of λ_F from RP > 1,000 yr,
and the union bounds. `m1disp_plots` draws (and saves as `m1disp_fig<n>.pdf`):

| Figure | Content | How to read |
|---|---|---|
| 1 | runs (marker per ZA) and stripe mean ± 1 sd per direction (first case); stripe means of the other cases | spread and trend of the demand; dashed = limit. Other hazard cases: same means, moved along the RP axis |
| 2 | fragility P(D > L \| RP), log scale | circles = stripes; curve = interpolation. Very small values come from the fitted tail, not from observed runs |
| 3 | 50-yr exceedance P(D₅₀ > d) | read at the limit (dash-dot). Dotted: tail 0; solid: tail at last stripe; dashed: tail = 1; colour = case. The left plateau is the probability of at least one event in the stripe range in 50 yr (39% for the mean case) |
| 4 | deaggregation | cumulative share of λ_F vs RP; a late rise means that failures come from the strongest events |
| 5 | Monte Carlo verification | dots must lie on the line (within the DKW band); the left plateau is the probability of no event in range |

The structure `R(c)` saved in the results file holds everything: `R(c).stripes`,
`R(c).dir(k).D/za/stats/dem/res/mc`, `R(c).union`; see the help of `m1disp_fragility`.

---

## Limitations of the current results

Current dataset: `t04d_z60`, 2019 CS records, OLE and OLE×1.87 (16 runs each), SLE and
SLE×1.25 (15 runs each; SLE 7 diverged numerically at both levels and is excluded).

- **Four stripes**, nothing above 5,156 yr. The 50-year probability is an interval
  (0.0007–0.97%, mean hazard); the conservative bound is just below the 1% target and above it
  for the 95th and 1.3x hazard cases (1.6% and 2.3%).
- **One zenith angle (60°)**: no ZA weighting. Axial gravity load is largest at ZA 0°, so axial
  demand may be higher there.
- **One orientation** per record (no rotated horizontals) and **one support configuration**.
- **15 runs per SLE stripe**: the upper tail of the demand rests on one record (SLE 15). At
  SLE×1.25 one run of 15 exceeds 20 mm, while the fitted lognormal gives a 4.5% chance of that:
  the fitted tail may be thin.
- **Vertical input** about half of AECOM's vertical target (branch B pending). The largest run
  (SLE 15, vertical PGA 1.32 g) shows that the vertical drives lateral demand at ZA 60°.
- **Limits, datum and probability target** are working assumptions (dev context §2, §9).
  Lift-off has no limit; per-axis OAD limits and segment rotations are not checked.
- **Hazard-curve uncertainty** is represented by approximate cases built from AECOM's fractile
  spectra at two return periods (Method §6), not by fractile hazard curves, which AECOM has not
  provided. The fractiles also omit some uncertainty (rate of Mw > 8.5, the 0.7 rock factor,
  ground-motion model coverage); the 1.3x case is a judgement allowance for it.

---

## Rules for working on this code

- Read the dev context first. `../post_process_s13_m1disp.m` is the reference script; its
  results (dev context §7) are regression values. Do not change them without a stated reason.
- Base MATLAB only (no Statistics Toolbox). No extrapolation beyond the stripes; always report
  the tail bounds.
- Run `tests/test_m1disp_core.m` after any change to `core/`.
- Do not mix old-tool (S12/S13, S91, S97) and new-tool results.
- Keep methodology, implementation and documentation changes separate, and say which one a
  change affects.

---

## Troubleshooting

| Symptom | Cause / fix |
|---|---|
| Extraction very slow or the mount dies | disk full from the mount-s3 cache: unmount, `rm -rf ~/.s3-cache/mountpoint-cache`, remount with `--max-cache-size 20000` |
| A per-run file of 0 bytes | extraction interrupted; delete it and rerun step A (resumes) |
| `Dropped invalid run …` | non-finite M1 displacements: the simulation diverged (ata-run still reports `done`). Check `t_nonfinite` and the run's `force_peaks.csv` |
| `Run(s) in more than one study file` | the same run listed twice in `opt.study_files` |
| `rp_yr must be set for every run` | the campaign is missing from `opt.rp_yr` in the extraction driver |
| `ZA … has no weight in opt.za_weights` | add the angle to `opt.za_weights` |
| `interp_dem` error about extrapolation | `rp_lo`/`rp_hi` outside the stripe range |
| i-mat licence error in `verify_rust_vs_st_m1disp` | `setenv('LSFORCEHOST','lm-matlab.maua.br'); imat_lic_checkin` |
