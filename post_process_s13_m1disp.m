%% post_process_s13_m1disp.m
% M1 segment displacement fragility from the S13 (+ S12 cases 1-6) peak data
% -------------------------------------------------------------------------
% DRAFT for review by the GMT Integrated Modeling group (Nov 2026).
% Replaces the analysis part of post_process_s13_M1disp.m (R. Romano,
% 22 Sep 2026), which was forked from D. Schwartz's 2019 scripts.
%
% WHAT THIS SCRIPT COMPUTES
%   The probability that, in a 50-year lifetime, at least one earthquake
%   makes some M1 segment exceed a displacement limit (radial or axial).
%
% METHOD (see the chat notes for the reasoning behind each step)
%   1. Demand per run   : peak displacement over the record, max over the
%                         7 segments (system demand: "any segment").
%   2. Demand per stripe: mean and dispersion over the 6 runs of a return
%                         period (3 zenith angles x 2 azimuths), weighted
%                         by the time spent at each zenith angle.
%   3. Fragility        : P(D > limit | RP), from the stripe distribution,
%                         interpolated in log10(RP) between stripes only.
%   4. Hazard convolution (primary result):
%                         lambda_F = sum_i P(D > L | RP_i) * dlambda_i
%                         P50      = 1 - exp(-50 * lambda_F)
%                         with lambda = 1/RP (annual exceedance rate).
%   5. Tail beyond the last stripe: reported as three bounds (see opt).
%   6. Verification     : known-answer tests, bin convergence, and an
%                         independent Monte Carlo of 50-year lifetimes.
%
% DATA LIMITATIONS (do not drop these when quoting results)
%   - One record per stripe; the dispersion is orientation-only (2 azimuths
%     chosen "close to worst case", 2019 strategy memo Ver 1.5, section
%     "Selection of Return Period For Short Period CMS Accelerograms").
%     It contains no record-to-record variability.
%   - 2018 CMS records, old Seismic Tool (uncoupled isolation filter).
%   - The with-damping 2,475-yr stripe is S12 cases 1-6 (CCSP2010_CMSshort),
%     a different record from the other stripes (SLE/OLE_CMSshort_4).
%   - Displacements include the static-support gap and the gravity offset
%     (radial gap 8 mm, axial gap 6.5 mm). Axial peaks are unsigned: the
%     peaks file cannot separate compression from lift-off.
%   - No hazard data beyond 2,475 yr.
%
% UNITS: displacement mm (peaks file is in m), time yr, rates 1/yr.
%
% REQUIREMENTS: base MATLAB (R2016b+ for local functions in scripts).
%   No Statistics Toolbox (normal tail via erfc, Poisson process via
%   exponential inter-arrival times). Also runs in GNU Octave 8 if the local
%   functions are moved to the top of the file.

clear; close all;

%% ===== 0. SETTINGS ======================================================
opt.data_dir   = '/home/rromano/Workspace/seismic-tool/Results/S12_S13/';
opt.make_plots = true;
opt.save_file  = 'fragility_results.mat';   % e.g. 'SXX_disp_fragility_results.mat'

% Displacement limits (mm). Working assumption agreed for the methodology
% work: Damper Peer Review slide 15 (lateral 20 mm, axial 20.5 mm). See the
% handoff-note open question "Displacement limit state" (OAD GMT-REQ-03215
% Table 5-20; slides 12-13 use 14.5 mm axial compression; slide 48 19 mm).
opt.limit_mm.radial = 20;
opt.limit_mm.axial  = 20.5;

% Allowance added to the axial peak (mm). The 2019 strategy memo added 6 mm
% "to account for nonlinearities in the static supports". 0 = not applied.
opt.axial_offset_mm = 0;

% Zenith-angle time weights for ZA = 0, 30, 60 deg (expected fraction of
% time at each ZA). Source to be confirmed (possibly GMT-DOC-02011).
opt.za_weights = [7 3 2]/12;

% Demand distribution within a stripe: 'normal' (as in the 2019 scripts)
% or 'lognormal' (common choice for peak responses; never negative).
opt.model = 'lognormal';

% Extra record-to-record dispersion, as a coefficient of variation.
% 0 = use the orientation-only dispersion from the runs (default).
% A non-zero value is an ASSUMPTION for sensitivity studies only.
opt.cov_rr = 0;

% Interpolation between stripes in log10(RP). No extrapolation is allowed.
opt.interp = 'pchip';

% Hazard integration range (yr) and number of bins in log10(RP).
% Lower end: events below 2 yr are assumed never to exceed the limit
% (the 2-yr stripe is already ~10 mm, mostly gap and gravity offset).
% Upper end: the last stripe. Events beyond it are handled by the tail bounds.
opt.rp_lo  = 2;
opt.rp_hi  = 2475;
opt.nbins  = 4000;
opt.T_life = 50;                % lifetime (yr)

% Monte Carlo verification
opt.run_mc  = true;
opt.mc_Nsim = 1e5;              % number of 50-yr lifetimes
opt.mc_seed = 20261106;

%% ===== 1. LOAD DATA =====================================================
S13 = load(fullfile(opt.data_dir, 'S13_peaks.mat'));
S12 = load(fullfile(opt.data_dir, 'S12_peaks.mat'));

assert(isequal(size(S13.res.disp.maxr), [42 7]), 'S13: expected 42 cases x 7 segments');
assert(size(S12.res.disp.maxr, 1) >= 6 && size(S12.res.disp.maxr, 2) == 7, ...
       'S12: expected at least 6 cases x 7 segments');

% Peak over the record, then max over the 7 segments: one number per run.
% The max over segments is the demand for the system event "any segment
% exceeds the limit during this earthquake". m -> mm.
peak.radial = 1000 * max([S13.res.disp.maxr; S12.res.disp.maxr(1:6,:)], [], 2);
peak.axial  = 1000 * max([S13.res.disp.maxz; S12.res.disp.maxz(1:6,:)], [], 2) ...
              + opt.axial_offset_mm;
% Rows 1-42 = S13 cases 1-42, rows 43-48 = S12 cases 1-6.

%% ===== 2. CASE MAP (from GMT_Earthquakes_S13_.xlsx and _S12_.xlsx) =======
% Each stripe has 6 consecutive runs in this order:
%   ZA 0 / az 0, ZA 0 / az 45, ZA 30 / az 0, ZA 30 / az 45, ZA 60 / az 0, ZA 60 / az 45
% (FEM names ..._00EL_, _30EL_, _60EL_ denote zenith angle 0/30/60 deg.)
% Return periods per the 2019 memo: SLE = 2,475 yr, SLE x 0.57 = 500 yr
% ("using scaling", 2018 hazard; not checked against AECOM Add. 2 Tab. 4-1),
% OLE = 100 yr, RLE = 2 yr. Damping = linear actuator damping (N s/m).
%            first row  record                   scale  damping  RP (yr)
stripe_def = {  1,  'SLE_CMSshort_4 (S13)',     0.57,   1800,    500;
                7,  'OLE_CMSshort_4 (S13)',     1.00,   1800,    100;
               13,  'RLE_1 (S13)',              1.00,   1800,      2;
               19,  'SLE_CMSshort_4 (S13)',     1.00,      0,   2475;
               25,  'SLE_CMSshort_4 (S13)',     0.57,      0,    500;
               31,  'OLE_CMSshort_4 (S13)',     1.00,      0,    100;
               37,  'RLE_1 (S13)',              1.00,      0,      2;
               43,  'CCSP2010_CMSshort (S12)',  1.00,   1800,   2475 };
za_group = [1 1 2 2 3 3];   % zenith-angle group of the 6 runs in a stripe

configs = struct('name', {'With actuator damping (1800 N s/m)', 'No actuator damping'}, ...
                 'damping', {1800, 0});
dirs = {'radial', 'axial'};

%% ===== 3. STRIPE STATISTICS AND DEMAND MODELS ===========================
for c = 1:numel(configs)
    sel = find([stripe_def{:,4}] == configs(c).damping);
    [~, order] = sort([stripe_def{sel,5}]);          % ascending RP
    sel = sel(order);
    configs(c).stripes = sel;
    configs(c).rp      = [stripe_def{sel,5}];
    for k = 1:numel(dirs)
        dname = dirs{k};
        m = zeros(size(sel)); s = m; runs = zeros(6, numel(sel));
        for j = 1:numel(sel)
            rows = stripe_def{sel(j),1} + (0:5);
            runs(:,j) = peak.(dname)(rows);
            [m(j), s(j)] = stripe_stats(runs(:,j), za_group, opt.za_weights, ...
                                        opt.model, opt.cov_rr);
        end
        dem.logrp  = log10(configs(c).rp);
        dem.m      = m;          % mm (normal) or mean of ln(mm) (lognormal)
        dem.s      = s;          % mm (normal) or std of ln(mm) (lognormal)
        dem.model  = opt.model;
        dem.interp = opt.interp;
        configs(c).(dname).dem  = dem;
        configs(c).(dname).runs = runs;
    end
end

%% ===== 4. HAZARD CONVOLUTION (PRIMARY RESULT) ===========================
for c = 1:numel(configs)
    for k = 1:numel(dirs)
        dname = dirs{k};
        L = opt.limit_mm.(dname);
        r = hazard_convolution(configs(c).(dname).dem, L, opt.rp_lo, opt.rp_hi, ...
                               opt.nbins, opt.T_life);
        r.limit_mm = L;
        r.p_stripe = p_exceed(L, configs(c).(dname).dem.m, ...
                              configs(c).(dname).dem.s, opt.model);
        configs(c).(dname).res = r;
    end
    % Radial OR axial in the same lifetime. The joint behaviour of the two
    % directions is not modelled, so only bounds are given:
    %   max(lambda_r, lambda_z) <= lambda_union <= lambda_r + lambda_z
    lr = configs(c).radial.res.lamF; lz = configs(c).axial.res.lamF;
    configs(c).union.P50_lo = 1 - exp(-opt.T_life * max(lr, lz));
    configs(c).union.P50_hi = 1 - exp(-opt.T_life * (lr + lz));
end

%% ===== 5. REPORT ========================================================
fprintf('\nM1 displacement fragility, S13 + S12(1:6), model = %s, cov_rr = %.2f\n', ...
        opt.model, opt.cov_rr);
fprintf('Hazard range %g-%g yr, %d bins, lifetime %g yr, ZA weights [%s]\n', ...
        opt.rp_lo, opt.rp_hi, opt.nbins, opt.T_life, num2str(opt.za_weights, '%.3f '));
fprintf('Limits: radial %.1f mm, axial %.1f mm (axial offset %.1f mm)\n\n', ...
        opt.limit_mm.radial, opt.limit_mm.axial, opt.axial_offset_mm);
for c = 1:numel(configs)
    fprintf('%s\n', configs(c).name);
    for k = 1:numel(dirs)
        dname = dirs{k}; r = configs(c).(dname).res; dem = configs(c).(dname).dem;
        fprintf('  %-6s  RP (yr):          %s\n', dname, sprintf('%9g', configs(c).rp));
        if strcmp(opt.model, 'normal')
            fprintf('          mean (mm):        %s\n', sprintf('%9.2f', dem.m));
            fprintf('          std  (mm):        %s\n', sprintf('%9.2f', dem.s));
        else
            fprintf('          median (mm):      %s\n', sprintf('%9.2f', exp(dem.m)));
            fprintf('          beta (ln units):  %s\n', sprintf('%9.3f', dem.s));
        end
        fprintf('          P(D > L | stripe): %s\n', sprintf('%9.4f', r.p_stripe));
        fprintf('          P50 (%%): tail 0: %.3f | tail at P(D>L|%g yr): %.3f | tail = 1: %.3f\n', ...
                100*r.P50, opt.rp_hi, 100*r.P50_tail_last, 100*r.P50_tail_one);
        fprintf('          share of lambda_F from RP > 1000 yr (within range): %.0f%%\n', ...
                100*(1 - interp1(r.logrp_c, r.deagg, 3, 'linear', 'extrap')));
    end
    fprintf('  radial OR axial, P50 bounds (tail 0): %.3f%% to %.3f%%\n\n', ...
            100*configs(c).union.P50_lo, 100*configs(c).union.P50_hi);
end

%% ===== 6. VERIFICATION ==================================================
fprintf('Verification\n');
ok = true;

% V1. Limit below the demand floor: every event in the range exceeds, so
%     P50 = 1 - exp(-T (1/rp_lo - 1/rp_hi)).
dem = configs(1).radial.dem;
r = hazard_convolution(dem, 1, opt.rp_lo, opt.rp_hi, opt.nbins, opt.T_life);
P_exp = 1 - exp(-opt.T_life * (1/opt.rp_lo - 1/opt.rp_hi));
ok = report_test('V1 limit below floor', r.P50, P_exp, 1e-9) && ok;

% V2. Deterministic demand (no dispersion) crossing the limit at RP*:
%     P50 = 1 - exp(-T (1/RP* - 1/rp_hi)). Test input, not a result.
dtest.logrp = log10([opt.rp_lo opt.rp_hi]); dtest.m = [10 30]; dtest.s = [1e-9 1e-9];
dtest.model = 'normal'; dtest.interp = 'linear';
logrp_star = dtest.logrp(1) + (20 - 10)/(30 - 10) * diff(dtest.logrp);
r = hazard_convolution(dtest, 20, opt.rp_lo, opt.rp_hi, opt.nbins, opt.T_life);
P_exp = 1 - exp(-opt.T_life * (10^-logrp_star - 1/opt.rp_hi));
ok = report_test('V2 deterministic demand', r.P50, P_exp, 1e-3) && ok;

% V3. Bin convergence: doubling the bins must not change the result.
for c = 1:numel(configs)
    for k = 1:numel(dirs)
        dname = dirs{k}; r1 = configs(c).(dname).res;
        r2 = hazard_convolution(configs(c).(dname).dem, r1.limit_mm, opt.rp_lo, ...
                                opt.rp_hi, 2*opt.nbins, opt.T_life);
        ok = report_test(sprintf('V3 bins, %s, %s', configs(c).name, dname), ...
                         r2.P50, r1.P50, 1e-3) && ok;
    end
end

% V4. Independent Monte Carlo of lifetimes (no bins; continuous sampling
%     of the hazard). Compares (a) the CDF of the 50-yr maximum and (b) P50.
if opt.run_mc
    rng(opt.mc_seed);
    for c = 1:numel(configs)
        dem = configs(c).radial.dem; L = opt.limit_mm.radial;
        D50 = mc_lifetime_max(dem, opt.rp_lo, opt.rp_hi, opt.T_life, opt.mc_Nsim);
        dgrid = linspace(5, 30, 101);
        F_an = cdf50_analytic(dem, dgrid, opt.rp_lo, opt.rp_hi, opt.nbins, opt.T_life);
        F_mc = mean(bsxfun(@le, D50(:), dgrid), 1);
        % Dvoretzky-Kiefer-Wolfowitz band: max CDF error at 95% confidence
        eps95 = sqrt(log(2/0.05) / (2*opt.mc_Nsim));
        dmax = max(abs(F_mc - F_an));
        pass = dmax <= eps95;
        fprintf('  V4a MC CDF of 50-yr max, %s: max|diff| = %.4f (95%% band %.4f)  %s\n', ...
                configs(c).name, dmax, eps95, pf_str(pass));
        ok = ok && pass;
        P_mc = mean(D50 > L);
        se   = sqrt(max(P_mc*(1 - P_mc), 1/opt.mc_Nsim) / opt.mc_Nsim);
        P_an = configs(c).radial.res.P50;
        pass = abs(P_mc - P_an) <= 3*se;
        fprintf('  V4b MC P50 radial, %s: MC %.4f%% +/- %.4f%% (1 s.e.), analytic %.4f%%  %s\n', ...
                configs(c).name, 100*P_mc, 100*se, 100*P_an, pf_str(pass));
        ok = ok && pass;
        configs(c).radial.mc.D50 = D50; configs(c).radial.mc.dgrid = dgrid;
        configs(c).radial.mc.F_mc = F_mc; configs(c).radial.mc.F_an = F_an;
    end
end
fprintf('Verification overall: %s\n\n', pf_str(ok));

%% ===== 7. PLOTS =========================================================
if opt.make_plots
    col = {[0 0.45 0.74], [0.85 0.33 0.10]};
    mk  = {'o', 's', '^'};                         % ZA 0, 30, 60

    % Fig 1: run data and stripe statistics
    figure(1); clf;
    for k = 1:numel(dirs)
        dname = dirs{k};
        subplot(1, 2, k); hold on; h = [];
        for c = 1:numel(configs)
            x = log10(configs(c).rp); runs = configs(c).(dname).runs;
            for g = 1:3
                xr = x + 0.03*(c - 1.5);
                plot(xr, runs(za_group == g, :), mk{g}, 'Color', col{c}, 'HandleVisibility', 'off');
            end
            [mu, sg] = summary_mm(configs(c).(dname).dem);
            h(c) = errorbar(x + 0.03*(c - 1.5), mu, sg, '-');
            set(h(c), 'Color', col{c}, 'LineWidth', 1.5);
        end
        plot([0 3.6], opt.limit_mm.(dname)*[1 1], 'k--');
        grid on; xlim([0 3.6]);
        xlabel('log_{10}(return period, yr)'); ylabel(['Peak ' dname ' displacement (mm)']);
        title(['Runs (o ZA0, s ZA30, ^ ZA60) and stripe mean +/- 1 sd, ' dname]);
        legend(h, {configs.name}, 'Location', 'northwest');
    end

    % Fig 2: fragility curves P(D > L | RP)
    figure(2); clf;
    for k = 1:numel(dirs)
        dname = dirs{k}; subplot(1, 2, k); h = [];
        for c = 1:numel(configs)
            r = configs(c).(dname).res;
            h(c) = semilogx(10.^r.logrp_c, r.p_c, '-', 'Color', col{c}, 'LineWidth', 1.5); hold on;
            semilogx(configs(c).rp, r.p_stripe, 'o', 'Color', col{c}, 'HandleVisibility', 'off');
        end
        grid on; xlabel('Return period (yr)'); ylabel('P(D > L | RP)');
        title(sprintf('Fragility, %s, L = %.1f mm', dname, opt.limit_mm.(dname)));
        legend(h, {configs.name}, 'Location', 'northwest');
    end

    % Fig 3: 50-yr exceedance curves with tail bounds (compare slide 48)
    figure(3); clf;
    dgrid = linspace(5, 35, 151);
    for k = 1:numel(dirs)
        dname = dirs{k}; subplot(1, 2, k); h = [];
        for c = 1:numel(configs)
            dem = configs(c).(dname).dem;
            [~, lam] = cdf50_analytic(dem, dgrid, opt.rp_lo, opt.rp_hi, opt.nbins, opt.T_life);
            pl = p_exceed(dgrid, interp_dem(dem, log10(opt.rp_hi), 'm'), ...
                          interp_dem(dem, log10(opt.rp_hi), 's'), dem.model);
            P0 = 1 - exp(-opt.T_life*lam);
            P1 = 1 - exp(-opt.T_life*(lam + pl/opt.rp_hi));
            P2 = 1 - exp(-opt.T_life*(lam + 1/opt.rp_hi));
            h(c) = semilogy(dgrid, 100*P1, '-', 'Color', col{c}, 'LineWidth', 1.5); hold on;
            semilogy(dgrid, 100*P0, ':', 'Color', col{c}, 'HandleVisibility', 'off');
            semilogy(dgrid, 100*P2, '--', 'Color', col{c}, 'HandleVisibility', 'off');
        end
        semilogy(opt.limit_mm.(dname)*[1 1], [1e-3 1e2], 'k-.');
        semilogy(dgrid([1 end]), [1 1], 'k:');
        grid on; ylim([1e-3 1e2]);
        xlabel(['50-yr maximum ' dname ' displacement d (mm)']);
        ylabel('P(D_{50} > d) (%)');
        title(['Solid: tail at last stripe; dotted: no tail; dashed: tail = 1 (' dname ')']);
        legend(h, {configs.name}, 'Location', 'southwest');
    end

    % Fig 4: where the failure rate comes from (deaggregation)
    figure(4); clf;
    for k = 1:numel(dirs)
        dname = dirs{k}; subplot(1, 2, k); h = [];
        for c = 1:numel(configs)
            r = configs(c).(dname).res;
            if r.P50 > 1e-6                % skip results that are numerically zero
                h(end+1) = semilogx(10.^r.logrp_c, 100*r.deagg, '-', 'Color', col{c}, ...
                                    'LineWidth', 1.5); hold on;  %#ok<SAGROW>
            end
        end
        grid on; xlabel('Return period (yr)'); ylabel('Cumulative share of \lambda_F (%)');
        title(sprintf('Deaggregation, %s, L = %.1f mm (within range)', dname, opt.limit_mm.(dname)));
    end

    % Fig 5: Monte Carlo verification
    if opt.run_mc
        figure(5); clf; h = [];
        for c = 1:numel(configs)
            mc = configs(c).radial.mc;
            h(end+1) = plot(mc.dgrid, mc.F_an, '-', 'Color', col{c}, 'LineWidth', 1.5); hold on; %#ok<SAGROW>
            plot(mc.dgrid, mc.F_mc, '.', 'Color', col{c}, 'HandleVisibility', 'off');
        end
        grid on; xlabel('50-yr maximum radial displacement d (mm)'); ylabel('P(D_{50} <= d)');
        title('Verification: analytic CDF (lines) vs Monte Carlo lifetimes (dots)');
        legend(h, {configs.name}, 'Location', 'southeast');
    end
end

if ~isempty(opt.save_file)
    save(opt.save_file, 'opt', 'configs', 'stripe_def', 'peak');
end

%% ===== LOCAL FUNCTIONS =================================================

function [m, s] = stripe_stats(D, group, w, model, cov_rr)
% Mean and dispersion of one stripe (6 runs), weighting the zenith-angle
% groups by the time spent at each ZA. The total variance of a weighted
% mixture is the weighted within-group variance plus the weighted spread
% of the group means about the overall mean.
%   normal   : statistics of D (mm)
%   lognormal: statistics of ln(D)
if strcmp(model, 'lognormal'), X = log(D); else, X = D; end
ng = max(group); mk = zeros(1, ng); sk = mk;
for g = 1:ng
    mk(g) = mean(X(group == g));
    sk(g) = std(X(group == g));         % n-1 normalisation; n = 2 here
end
m = w * mk(:);
s = sqrt(w * (sk(:).^2) + w * ((mk(:) - m).^2));
if cov_rr > 0                            % assumed record-to-record term
    if strcmp(model, 'lognormal')
        s = sqrt(s^2 + log(1 + cov_rr^2));
    else
        s = sqrt(s^2 + (cov_rr*m)^2);
    end
end
end

function y = interp_dem(dem, logrp, field)
% Interpolate the stripe mean ('m') or dispersion ('s') in log10(RP).
% Interpolation only: outside the stripes the result is an error, because
% the data say nothing there (MATLAB's pchip would otherwise extrapolate).
y = interp1(dem.logrp, dem.(field), logrp, dem.interp, NaN);
tol = 1e-9;
y(logrp >= dem.logrp(end) - tol & logrp <= dem.logrp(end) + tol) = dem.(field)(end);
y(logrp >= dem.logrp(1)   - tol & logrp <= dem.logrp(1)   + tol) = dem.(field)(1);
assert(~any(isnan(y(:))), 'Demand requested outside the stripe range (no extrapolation).');
if strcmp(field, 's')
    assert(all(y(:) >= 0), 'Interpolated dispersion is negative.');
end
end

function p = p_exceed(L, m, s, model)
% P(D > L) for a normal or lognormal demand. Uses erfc (no toolbox).
% Works element-wise; L, m, s must be the same size or scalars/compatible.
if strcmp(model, 'lognormal'), z = (log(L) - m) ./ s; else, z = (L - m) ./ s; end
p = 0.5 * erfc(z / sqrt(2));
end

function r = hazard_convolution(dem, L, rp_lo, rp_hi, nbins, T)
% Annual failure rate lambda_F = integral of P(D > L | RP) over the hazard,
% midpoint rule in log10(RP). dlambda is the rate of earthquakes whose
% return period falls in each bin: 1/RP_left - 1/RP_right (1/yr).
e   = linspace(log10(rp_lo), log10(rp_hi), nbins + 1);
c   = (e(1:end-1) + e(2:end)) / 2;
dl  = 10.^(-e(1:end-1)) - 10.^(-e(2:end));
p   = p_exceed(L, interp_dem(dem, c, 'm'), interp_dem(dem, c, 's'), dem.model);
dlF = p .* dl;
r.lamF    = sum(dlF);
r.P50     = 1 - exp(-T * r.lamF);
% Events rarer than rp_hi occur at rate 1/rp_hi. Their exceedance
% probability is unknown; bracket it.
p_last    = p_exceed(L, dem.m(end), dem.s(end), dem.model);
r.P50_tail_last = 1 - exp(-T * (r.lamF + p_last / rp_hi));
r.P50_tail_one  = 1 - exp(-T * (r.lamF + 1 / rp_hi));
r.logrp_c = c;
r.p_c     = p;
if r.lamF > 0, r.deagg = cumsum(dlF) / r.lamF; else, r.deagg = zeros(size(dlF)); end
end

function [F, lam] = cdf50_analytic(dem, dgrid, rp_lo, rp_hi, nbins, T)
% CDF of the 50-yr maximum demand (no tail): P(D50 <= d) = exp(-T lambda(d)),
% where lambda(d) is the annual rate of earthquakes producing D > d.
e   = linspace(log10(rp_lo), log10(rp_hi), nbins + 1);
c   = (e(1:end-1) + e(2:end)) / 2;
dl  = 10.^(-e(1:end-1)) - 10.^(-e(2:end));
m   = interp_dem(dem, c, 'm'); s = interp_dem(dem, c, 's');
lam = zeros(size(dgrid));
for i = 1:numel(dgrid)
    lam(i) = sum(p_exceed(dgrid(i), m, s, dem.model) .* dl);
end
F = exp(-T * lam);
end

function D50 = mc_lifetime_max(dem, rp_lo, rp_hi, T, Nsim)
% Monte Carlo of Nsim consecutive lifetimes of T years. Independent of the
% binned integral: earthquake times form a Poisson process (exponential
% inter-arrival times) and each earthquake's return period is drawn
% continuously from the hazard, using P(RP > r | event) proportional to
% 1/r - 1/rp_hi. Lifetimes with no event get 0 (no exceedance).
Lam  = 1/rp_lo - 1/rp_hi;                % rate of events in range (1/yr)
Ttot = T * Nsim;
n0   = ceil(Lam*Ttot + 10*sqrt(Lam*Ttot) + 10);
t    = cumsum(-log(rand(n0, 1)) / Lam);
while t(end) < Ttot                      % very unlikely; extend if needed
    t = [t; t(end) + cumsum(-log(rand(n0, 1)) / Lam)]; %#ok<AGROW>
end
t     = t(t < Ttot);
logrp = -log10(1/rp_hi + rand(size(t)) * Lam);
m = interp_dem(dem, logrp, 'm'); s = interp_dem(dem, logrp, 's');
x = m + s .* randn(size(t));
if strcmp(dem.model, 'lognormal'), x = exp(x); end
life = min(floor(t / T) + 1, Nsim);
D50  = accumarray(life, x, [Nsim 1], @max, 0);
end

function [mu, sg] = summary_mm(dem)
% Stripe summary in mm for plotting (mean +/- sd, or median and a
% symmetric approximation of the lognormal spread).
if strcmp(dem.model, 'lognormal')
    mu = exp(dem.m); sg = mu .* dem.s;
else
    mu = dem.m; sg = dem.s;
end
end

function pass = report_test(name, got, expected, reltol)
err  = abs(got - expected) / max(abs(expected), 1e-8);   % absolute floor for ~0 results
pass = err <= reltol;
fprintf('  %-60s got %.6g, expected %.6g, rel. err %.1e  %s\n', name, got, expected, err, pf_str(pass));
end

function s = pf_str(pass)
if pass, s = 'PASS'; else, s = 'FAIL'; end
end
