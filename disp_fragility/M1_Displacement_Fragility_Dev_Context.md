# M1 Displacement Fragility — Development Context for Claude Code

Summary of the claude.ai project chat (Nov 2026) on the M1 displacement failure mode.
Put this file in the repository (e.g. `docs/`) and point to it from `CLAUDE.md`
(suggested snippet in §11). It complements the project handoff note
(`M1_Fragility_Analysis_Project_Handoff_Note.md`, Rev 4, 4 Nov 2026), which remains the
status page for the overall fragility work.

**Status (4 Dec 2026):** the new-tool pipeline of §8 is in place (`README.md` in this folder:
method, user guide, adding data). The core reproduces §7 in MATLAB R2022b (`tests/test_m1disp_core.m`,
all PASS; V4 now 10⁶ lives, 99.9% band). New-tool results: `t04d_z60`, 2019 CS, four stripes
(OLE, OLE×1.87, SLE, SLE×1.25; 100–5,156 yr), 62 valid runs; P₅₀ (lateral, mean hazard) =
0.0007% to 0.97% (tail-governed). Hazard cases: AECOM 95th fractile spectra and a bounding
×1.3: conservative bound 1.6% and 2.3%. Next: rerun the stripes with the updated model, last
stripe SLE×1.36 or ×1.6 instead of ×1.25 (README, *Next run set*). Slides in `slides/`. The remainder of this file is the original context.

**Original next task (done):** write the displacement fragility script for the **new Seismic Tool** results,
based on `post_process_s13_m1disp.m`. The analysis core should carry over unchanged; the main
work is a data adapter for the new output format (§8). The user will provide an example script
that retrieves displacement data from a new-tool simulation.

---

## 1. Working rules (from the project instructions)

- Keep **methodology**, **implementation** and **documentation** separate; state which layer a
  change affects.
- **Verification before validation:** known-answer tests and convergence checks before any
  comparison of fragility results.
- **Do not mix datasets.** S91 (linear supports, regression reference only), S97, S12/S13 (old
  tool) and new-tool runs are not combined as physical results.
- **No synthetic data analysis without asking.** Constructed inputs are allowed only as
  known-answer *test* inputs, clearly labelled.
- Show derivations and units (mm, s, yr, g; psi for stress). Flag assumptions explicitly.
- Cite GMT documents by number and section/table/slide.
- AI review findings (15 Oct 2026 review, C1–C4, M1–M5) are proposals until accepted by the group.
- The user is a feedback-control engineer, not a seismic specialist: explain analysis concepts
  plainly, with the reasoning behind each choice.

---

## 2. Displacement limit state — sources and status

Exceeding the static-support stroke is expected to break the mirror through impact of the bolt
holding the static support (Damper Peer Review, slide 15).

| Source | Lateral | Axial | Notes |
|---|---|---|---|
| Damper Peer Review (M1S SA, Section 1, D. Schwartz, 2022), slide 15; reproduced in Seismic Analysis Handoff V1 (15 Jan 2026), Fig. 1 | 20 mm | 20.5 mm | "From motion budget (removing certain tolerance terms)" |
| Same deck, slides 12–13 | 20 mm | 14.5 mm compression; lift-off "NA (6 mm gap)" | Axial is signed: compression and lift-off have separate limits |
| Same deck, slide 48 (SPIE 2020 result) | — | 19 mm "motion limit" | Curve labelled static-support axial displacement; dataset unknown |
| OAD GMT-REQ-03215 Rev K, §5.2.5, Table 5-20 | X, Y ≤ 17 mm (REQ-L3-OAD-36208/36212) | Z ≤ 12 mm (36216) | Also Rx, Ry ≤ 5 mrad, Rz ≤ 0.75 mrad; relative to cell, M1-A coordinates; "minimum range of motion the cell must allow"; cites GMT-REF-03054 |
| 2019 Strategy memo Ver 1.5 (comment) | 16 mm stroke, 2 mm margin | — | Displacements include the gap; axial adds 6 mm for static-support nonlinearity |

**Working assumption for methodology development: lateral 20 mm, axial 20.5 mm.**
Open (handoff note, "Displacement limit state"): which numbers apply; displacement datum (relative
to cell? includes gap?); per-axis vs radial magnitude (√(X²+Y²) ≤ 17 mm is stricter than per-axis
checks, by up to √2); rotations (5 mrad at a support 3–4 m from the segment centre adds 15–20 mm
local axial motion, Δz = Rx·y − Ry·x); probability target (OAD rationale < 0.5%; slide 48 uses 1%;
2019 memo footnote: total 1.0–1.5%). GMT-REF-03054 (Active Optics Motion Budget) is being
requested.

---

## 3. Old-tool data: S12 and S13

**Origin.** S13 is the 24-run-per-damping-case set described in the 2019 strategy memo Ver 1.5,
section "Selection of Return Period For Short Period CMS Accelerograms": 6 runs at each of 2, 100,
500 ("using scaling") and 2,475 yr; 2 runs at each ZA 0/30/60; azimuths "chosen as close to worst
case". It was used for the actuator damper sensitivity analysis. `.mat` files created 6 Feb 2019.
Records are **2018 CMS** (CS records came later, AECOM Addendum 2, Jan 2020): this is chronology,
not a conservative choice, and CMS conservatism for displacement is not established.

**Run matrices** (`GMT_Earthquakes_S12_.xlsx`, `GMT_Earthquakes_S13_.xlsx`): isolation filter
`BaseIsolationFilter06` (none for RLE, since RLE does not overcome isolator friction); static
supports kr = 125,000 N/m, kz = 250,000 N/m; gaps 8 mm radial, 6.5 mm axial; static-support
damping ratio 0.07; component damping 0.01; dt = 1e-3 s, N0 = 10; FEM
`BB_FSM_PDRP_00AZ_{00,30,60}EL_hfpier_cb` where `00EL/30EL/60EL` = **zenith angle** 0/30/60
(checked: at ZA 0 the centre segment shows ~1.9 mm radial vs ~9.3 mm off-axis under RLE).

**Case map used** (rows of `[S13 1–42; S12 1–6]`; each stripe = 6 runs ordered
ZA0/az0, ZA0/az45, ZA30/az0, ZA30/az45, ZA60/az0, ZA60/az45):

| First row | Record | Scale | Act. damping (N·s/m) | RP (yr) |
|---|---|---|---|---|
| 1 | SLE_CMSshort_4 (S13) | 0.57 | 1800 | 500 |
| 7 | OLE_CMSshort_4 (S13) | 1.00 | 1800 | 100 |
| 13 | RLE_1 (S13) | 1.00 | 1800 | 2 |
| 19 | SLE_CMSshort_4 (S13) | 1.00 | 0 | 2,475 |
| 25 | SLE_CMSshort_4 (S13) | 0.57 | 0 | 500 |
| 31 | OLE_CMSshort_4 (S13) | 1.00 | 0 | 100 |
| 37 | RLE_1 (S13) | 1.00 | 0 | 2 |
| 43 | CCSP2010_CMSshort (S12 cases 1–6) | 1.00 | 1800 | 2,475 |

The with-damping 2,475-yr stripe is a **different record** (S12 CCSP2010) from the other stripes.
RP of SLE × 0.57 = 500 yr is per the 2018 hazard; not checked against AECOM Addendum 2 Table 4-1.

**`*_peaks.mat` structure** (`params`, `res`, `times`):
- `res.disp.maxr`, `res.disp.maxz`, `res.disp.maxnorm`: [cases × 7 segments], **metres**, peak over
  the record. `maxr` = lateral magnitude; `maxz` = **unsigned** axial peak (compression and lift-off
  cannot be separated); `maxnorm` = combined norm.
- Peaks **include the gap and the gravity offset**: RLE (2 yr) peaks are ~9–12 mm radial and ~9 mm
  axial with almost no seismic motion.
- `res.dispcircle.circ{seg}` [cases × 101]: meaning unknown (max over θ can exceed `maxr`); unused.
- `res.a`, `res.ss`, `res.act`, `res.total` (accelerations, forces). `res.cylinder` is a recursive
  nested copy (artifact).
- `params` holds **only the last case** (scalar struct) — case metadata must come from the run
  matrix.
- **Do not use S12 cases 43–54**: radial stiffness entered as 175 and 250 N/m (likely N/mm typos),
  giving 0.5–2.6 m displacements.

---

## 4. Review of the original `post_process_s13_M1disp.m` / `earthquake_MonteCarlo_simple_disp.m`

**Methodology**
1. Dispersion has no record-to-record variability: one record per stripe; spread = 2 azimuths ×
   3 ZA (CoV 5–12%). Results are extremely sensitive to it (radial 20 mm, with damping, replacing
   the spread by an assumed CoV: 0.06 → 0.054%, 0.10 → 1.05%, 0.15 → 4.5%, 0.20 → 11.3%).
2. No data above 2,475 yr; events beyond occur at 1/2,475 yr⁻¹ → up to 1 − exp(−50/2475) = 2.0%
   per 50 yr. With damping, ~51% of the in-range failure rate comes from RP > 1,000 yr.
3. Axial displacement not evaluated (only `maxr` used; variable `maxnorm_full1` and the y-label
   "external norm" are misleading). Axial is signed in reality; peaks file is unsigned.
4. With-damping 2,475-yr point from a different record; no-damping means non-monotonic
   (21.98 mm at 500 yr > 21.32 mm at 2,475 yr).
5. ZA weights [7, 3, 2]/12 = expected time at ZA 0/30/60 (user: possibly GMT-DOC-02011; not in
   project knowledge, to confirm). Hazard-dispersion adjustment (memo Fig. 13; slide 48
   "85 percentile model") not applied (relates to M4). Gaussian demand on total displacement.

**Implementation**
1. C2 present in the MC lifetime loop (first event of each lifetime after the first is dropped);
   causes up to 1.6% error in the 50-yr-max CDF.
2. The "MC vs direct integration" figure compared the MC 50-yr-maximum CDF with a Gaussian
   conditional on a 500-yr event — different quantities (CDF difference up to 58%).
3. MC integrates to 10^3.4 yr, DI to 10^3.8 yr: different hazard ranges. With matched ranges
   they agree.
4. `interp1(...,'pchip')` extrapolates by default: beyond 2,475 yr the mean decreases and the
   standard deviation becomes negative, which flips the sign in the exceedance probability.
5. Housekeeping: `numE` is stochastic rounding, not Poisson; no seed; histogram CDF plotted at
   bin centres; `for perf_lim = radial_limits(1)` only; obscure `if(false == 0)` toggle.
   `get_me_sd` mixture-variance formula is correct.

---

## 5. Methodology adopted in `post_process_s13_m1disp.m` (draft, Nov 2026)

Concepts, in order (units: mm, yr, yr⁻¹):

1. **Demand per run** = peak displacement over the record, **max over segments** (system event
   "any segment exceeds").
2. **Stripe statistics** with ZA time weights w: mean m = Σ wₖ μₖ; variance
   s² = Σ wₖ σₖ² + Σ wₖ (μₖ − m)² (weighted mixture). Model `normal` (on D) or `lognormal`
   (on ln D). Optional assumed record-to-record term `cov_rr` (sensitivity only; default 0).
3. **Fragility** P(D > L | RP) = ½ erfc((L − m)/(s√2)) (normal; ln L for lognormal),
   interpolated in log10(RP) between stripes **only** (no extrapolation; error if requested).
4. **Hazard convolution (primary result).** λ = 1/RP. Bin rate Δλᵢ = 1/RP_left − 1/RP_right.
   λ_F = Σ P(D > L | RPᵢ) Δλᵢ; P₅₀ = 1 − exp(−50 λ_F). Exact for independent events because the
   displacement limit state is **not cumulative** (only whether some event exceeds matters).
   Events below 2 yr are assumed never to exceed (demand floor ~10 mm).
5. **Tail beyond the last stripe** (rate 1/RP_max) reported as three bounds: 0, P(D > L | RP_max),
   and 1.
6. **Deaggregation**: cumulative share of λ_F vs RP — shows which intensities drive failure and
   guides load-case design.
7. **Radial OR axial**: joint behaviour not modelled → bounds
   max(λ_r, λ_z) ≤ λ ≤ λ_r + λ_z.
8. **50-yr exceedance curve** P(D₅₀ > d) = 1 − exp(−50 λ(d)) over a displacement grid (same
   format as slide 48).
9. **Monte Carlo = verification only**: Poisson process via exponential inter-arrival times,
   continuous RP sampling with P(RP > r | event) ∝ 1/r − 1/RP_max (inverse transform:
   1/RP = 1/RP_max + u·(1/RP_min − 1/RP_max)), lifetime index floor(t/50)+1, `accumarray(@max)`.

**Settings (`opt`)**: `data_dir`, `make_plots`, `save_file`, `limit_mm.radial = 20`,
`limit_mm.axial = 20.5`, `axial_offset_mm = 0` (memo's +6 mm option), `za_weights = [7 3 2]/12`,
`model = 'normal'`, `cov_rr = 0`, `interp = 'pchip'`, `rp_lo = 2`, `rp_hi = 2475`,
`nbins = 4000`, `T_life = 50`, `run_mc = true`, `mc_Nsim = 1e5`, `mc_seed = 20261106`.

**Local functions (reusable core):** `stripe_stats`, `interp_dem` (no extrapolation, rejects
negative dispersion), `p_exceed`, `hazard_convolution` (returns `lamF`, `P50`, `P50_tail_last`,
`P50_tail_one`, `logrp_c`, `p_c`, `deagg`), `cdf50_analytic`, `mc_lifetime_max`, `summary_mm`,
`report_test`, `pf_str`. A demand model is a struct
`dem = struct('logrp',…, 'm',…, 's',…, 'model',…, 'interp',…)`.

**Figures:** (1) runs and stripe mean ± sd; (2) fragility curves; (3) 50-yr exceedance curves with
tail bounds; (4) deaggregation; (5) MC verification.

**Constraints:** base MATLAB R2016b+ (local functions in scripts), no Statistics Toolbox.
Tested in GNU Octave 8.4 by moving local functions to the top after `1;` and removing
`clear; close all;` (Octave's `errorbar` does not take name–value pairs; properties are set with
`set` afterwards).

---

## 6. Verification suite (keep for the new script)

| Test | What it checks | Expected |
|---|---|---|
| V1 | Limit below demand floor (L = 1 mm) | P₅₀ = 1 − exp(−50 (1/RP_lo − 1/RP_hi)) |
| V2 | Deterministic demand, linear in log10 RP from 10 to 30 mm, L = 20 mm (test input) | P₅₀ = 1 − exp(−50 (1/RP* − 1/RP_hi)), RP* at the crossing |
| V3 | Bin convergence (nbins → 2·nbins) | relative change ≤ 1e-3 |
| V4a | MC 50-yr-max CDF vs analytic | max diff ≤ DKW band √(ln(2/0.05)/(2N)) = 0.0043 for N = 1e5 |
| V4b | MC P₅₀ vs analytic | within 3 standard errors |

---

## 7. Reference results (regression values, S13 + S12(1:6), Octave 8.4)

Normal model, cov_rr = 0, 2–2,475 yr, 4,000 bins, limits 20 / 20.5 mm. P₅₀ in %, given as
"no tail / tail at last stripe / tail = 1".

| Config | Dir | Stripe means (mm), RP 2/100/500/2475 | Stripe sd (mm) | P(D>L \| stripe) | P₅₀ (%) | Share of λ_F from RP > 1000 yr |
|---|---|---|---|---|---|---|
| With damping | radial | 10.24 / 15.37 / 17.15 / 17.68 | 1.13 / 0.83 / 1.00 / 1.02 | 0 / 0 / 0.0021 / 0.0118 | 0.054 / 0.078 / 2.053 | 51% |
| With damping | axial | 9.09 / 11.25 / 12.61 / 14.17 | 0.23 / 0.40 / 0.57 / 0.27 | ≈0 | 0.000 / 0.000 / 2.000 | — |
| No damping | radial | 10.35 / 18.60 / 21.98 / 21.32 | 1.11 / 1.85 / 2.74 / 1.95 | 0 / 0.2245 / 0.7649 / 0.7499 | 27.707 / 28.794 / 29.153 | 7% |
| No damping | axial | 9.16 / 14.39 / 17.25 / 20.01 | 0.21 / 1.68 / 1.21 / 1.16 | 0 / 0.0001 / 0.0038 / 0.3357 | 0.500 / 1.173 / 2.490 | 80% |

Radial OR axial (no tail): with damping 0.054–0.054%; no damping 27.707–28.068%.

Other settings (P₅₀ %, same order: with/radial; with/axial; no/radial; no/axial):
- `model = 'lognormal'`: 0.084/0.116/2.082; 0/0/2.000; 27.692/28.785/29.138; 0.552/1.215/2.541.
- `cov_rr = 0.10` (assumed, added in quadrature): 1.788/2.042/3.752; 0/0/2.000;
  34.058/34.952/35.376; 1.938/2.758/3.899.
- Axial alternatives (with damping, earlier Python port): vs 14.5 mm → 0.10% (0.33% with tail at
  last stripe); `maxz + 6 mm` vs 20.5 mm → 0.10%.

MC check (seed 20261106, Octave RNG; MATLAB will give different draws): with damping 0.0470% ±
0.0069% vs analytic 0.0541%; no damping 27.593% ± 0.141% vs 27.707%. All V-tests PASS.

**Interpretation:** the damper benefit is confirmed qualitatively; compliance with a 1% target is
not established, because the dispersion lacks record-to-record variability and the region beyond
2,475 yr is unknown. These are old-tool, CMS, single-record results: methodology development only.

---

## 8. Next step: script for the new Seismic Tool

### 8.1 What changes and what does not
- **Unchanged (analysis core):** stripe statistics, interpolation without extrapolation, hazard
  convolution, tail bounds, deaggregation, union bounds, exceedance curves, verification suite.
- **New:** a data adapter that turns new-tool results into a standard run table; signed axial
  demand; per-support demand; case metadata read from run parameters rather than hard-coded rows.

The new tool couples the friction pendulum and the viscous dampers of the isolation system into
the structural simulation (no uncoupled isolation filter; Workshop Assumption 1, §3.2, removed),
and provides the **relative displacement between mirror and cell at each static support / actuator
damper**.

### 8.2 Suggested structure
Split the script into functions so the core is reused by both datasets:
```
m1disp/
  core/      stripe_stats.m, interp_dem.m, p_exceed.m, hazard_convolution.m,
             cdf50_analytic.m, mc_lifetime_max.m
  adapters/  load_runs_s12s13.m      % old peaks files + case map (regression)
             load_runs_newtool.m     % new format (to write)
  tests/     test_known_answers.m    % V1-V3; V4 MC; regression vs §7 values
  post_process_s13_m1disp.m          % keep as the reference script
  post_process_<study>_m1disp.m      % new-tool driver
```
Regression requirement: running the core through `load_runs_s12s13` must reproduce §7.

### 8.3 Standard run table (adapter output) — proposed contract
One row per run:

| Field | Unit | Notes |
|---|---|---|
| `run_id`, `study`, `record_id` | — | Record ID needed to separate record-to-record from orientation spread |
| `scale`, `rp_yr`, `sa_g` | —, yr, g | Stripe intensity; RP from AECOM Addendum 2 Table 4-1 (T = 0.1 s), see handoff stripe table |
| `za_deg`, `az_deg` | deg | For ZA weighting; azimuth/input rotation |
| `config` | — | Damper/support configuration label (e.g. damping law and value) |
| `d_lat_mm` | mm | max over time and supports of lateral magnitude √(dx² + dy²) |
| `d_ax_comp_mm` | mm | max over time and supports of axial motion **into** the support (positive) |
| `d_ax_lift_mm` | mm | max over time and supports of axial motion **away** (lift-off) |
| `per_support` | struct | optional: per-support/segment peaks for diagnostics and per-support limits |

Stripe grouping then comes from `(config, rp_yr)`; ZA weights from `za_deg`.

### 8.4 Questions to settle when the example retrieval script arrives
1. Units and sign conventions; local frame at each support (which axis is "axial"; lateral
   components).
2. Datum: relative to cell (OAD definition) or to the static-support contact? Gap included?
   Gravity offset included (old peaks were ~10 mm at 2 yr)?
3. Output rate (requirement: ≥ 250 Hz; integration 1e-3 s) and record length; is `params_all`
   populated?
4. Number and location of supports per segment; does the output include the centre segment (7)?
5. Are segment rotations available (needed for OAD Rx/Ry/Rz checks)?
6. Peak definition: max over time of the lateral magnitude vs per-axis X/Y (OAD per-axis limits).
7. Case metadata available in the results (record ID, scale, ZA, az, configuration)?

### 8.5 Load-case implications (for the new-tool run design)
- Several **CS records per stripe** at the intensities that dominate the deaggregation (≥ 500 yr
  with dampers) to measure record-to-record dispersion.
- At least one stripe **above the SLE** (handoff stripe table: SLE × 1.36 ≈ 6,880 yr; SLE × 1.85 ≈
  20,400 yr) to close the tail bounds.
- Few runs at low intensity (2–100 yr contribute < 1% of λ_F with dampers).
- Same runs feed the stress analysis; the displacement case mainly constrains the top stripes.

---

## 9. Open items (displacement-specific)
- [ ] Limits, datum, per-axis vs radial, rotations, probability target (§2); GMT-REF-03054.
- [ ] Confirm the ZA-weight source (possibly GMT-DOC-02011).
- [ ] Is S12 `CCSP2010_CMSshort` the same SLE record as `SLE_CMSshort_4`? (Old data only.)
- [ ] Meaning of `res.dispcircle.circ` (old data only; low priority).
- [ ] Demand model choice (normal vs lognormal; model the dynamic part D − D_static?).
- [ ] Hazard-dispersion / fractile treatment (finding M4; memo Fig. 13).
- [ ] Combination of displacement and stress failure modes into a system probability.
- [x] MATLAB confirmation of the §7 values: reproduced through the extracted core
      (`tests/test_m1disp_core.m`, R2022b, 2 Dec 2026). The reference script itself was not rerun.

## 10. Proposed handoff-note updates
- Decision: for the displacement limit state, direct integration (hazard convolution) is the
  primary method; Monte Carlo is verification only. Reason: non-cumulative limit state; the
  Poisson formula is exact.
- Load-case open question: add "records per stripe at ≥ 500 yr" and "stripe above the SLE" for
  the displacement limit state.
- Note: ZA weights [7, 3, 2]/12 = expected time at ZA 0/30/60; source to confirm.

## 11. Suggested `CLAUDE.md` snippet
```markdown
## M1 displacement fragility
- Read docs/M1_Displacement_Fragility_Dev_Context.md before working on displacement scripts.
- Reference script: post_process_s13_m1disp.m (old tool, S13 + S12 cases 1-6). Its results in
  §7 of that file are regression values; do not change them without a stated reason.
- Base MATLAB only (no Statistics Toolbox); no extrapolation beyond the stripes; report tail bounds.
- Run the verification tests (V1-V4) after any change to the analysis core.
- Do not mix old-tool (S12/S13, S91, S97) and new-tool results.
```
