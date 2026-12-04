function [ok, R] = m1disp_verify(R, opt)
%M1DISP_VERIFY Verification V1-V4 (section 6 of post_process_s13_m1disp.m) on m1disp_fragility results.
%
%   V1  limit below the demand floor: P50 = 1 - exp(-T (1/rp_lo - 1/rp_hi))
%   V2  deterministic demand, linear in log10 RP from 10 to 30 mm, L = 20 mm
%       (test input, not a result)
%   V3  bin convergence (nbins -> 2 nbins), every case and limited direction
%   V4  Monte Carlo of lifetimes, first limited direction of each case:
%       (a) CDF of the 50-yr max within the DKW 95% band, (b) P50 within 3 s.e.
% opt.run_mc, opt.mc_Nsim, opt.mc_seed, opt.mc_alpha (DKW band confidence 1 - alpha;
% default 0.05) control V4. R(c).dir(k).mc is filled.

fprintf('Verification\n');
ok = true;
[c1, k1] = first_limited(R(1));
dem = R(1).dir(k1).dem;  lo = R(1).rp_lo;  hi = R(1).rp_hi;

% V1
r = hazard_convolution(dem, 1e-3, lo, hi, opt.nbins, opt.T_life);
ok = report_test('V1 limit below floor', r.P50, 1 - exp(-opt.T_life*(1/lo - 1/hi)), 1e-9) && ok;

% V2 (test input)
dt = struct('logrp', log10([lo hi]), 'm', [10 30], 's', [1e-9 1e-9], 'model', 'normal', 'interp', 'linear');
lstar = dt.logrp(1) + (20 - 10)/(30 - 10)*diff(dt.logrp);
r = hazard_convolution(dt, 20, lo, hi, opt.nbins, opt.T_life);
ok = report_test('V2 deterministic demand', r.P50, 1 - exp(-opt.T_life*(10^-lstar - 1/hi)), 1e-3) && ok;

% V3
for c = 1:numel(R)
    for k = 1:numel(R(c).dir)
        d = R(c).dir(k);
        if isempty(d.res) || ~isfinite(d.res.P50), continue; end
        r2 = hazard_convolution(d.dem, d.limit_mm, R(c).rp_lo, R(c).rp_hi, 2*opt.nbins, opt.T_life);
        ok = report_test(sprintf('V3 bins, %s, %s', R(c).name, d.name), r2.P50, d.res.P50, 1e-3) && ok;
    end
end

% V4
if isfield(opt, 'run_mc') && opt.run_mc
    rng(opt.mc_seed);
    for c = 1:numel(R)
        [~, k] = first_limited(R(c));
        d = R(c).dir(k);
        if ~isfinite(d.res.P50), continue; end
        D50 = mc_lifetime_max(d.dem, R(c).rp_lo, R(c).rp_hi, opt.T_life, opt.mc_Nsim);
        dgrid = linspace(min(d.stats.mean) - 4*max(d.stats.sd) - 2, max(d.stats.max) + 10, 101);
        F_an = cdf50_analytic(d.dem, dgrid, R(c).rp_lo, R(c).rp_hi, opt.nbins, opt.T_life);
        F_mc = mean(bsxfun(@le, D50(:), dgrid), 1);
        alpha = 0.05;  if isfield(opt, 'mc_alpha'), alpha = opt.mc_alpha; end
        band = sqrt(log(2/alpha)/(2*opt.mc_Nsim));          % DKW band, confidence 1 - alpha
        dmax = max(abs(F_mc - F_an));  pass = dmax <= band;
        fprintf('  V4a MC CDF of 50-yr max, %s, %s: max|diff| = %.4f (%.1f%% band %.4f)  %s\n', ...
            R(c).name, d.name, dmax, 100*(1 - alpha), band, pf_str(pass));
        ok = ok && pass;
        P_mc = mean(D50 > d.limit_mm);
        se = sqrt(max(P_mc*(1 - P_mc), 1/opt.mc_Nsim)/opt.mc_Nsim);
        pass = abs(P_mc - d.res.P50) <= 3*se;
        fprintf('  V4b MC P50, %s, %s: MC %.4f%% +/- %.4f%% (1 s.e.), analytic %.4f%%  %s\n', ...
            R(c).name, d.name, 100*P_mc, 100*se, 100*d.res.P50, pf_str(pass));
        ok = ok && pass;
        R(c).dir(k).mc = struct('D50', D50, 'dgrid', dgrid, 'F_mc', F_mc, 'F_an', F_an);
    end
end
fprintf('Verification overall: %s\n\n', pf_str(ok));
end

function [c, k] = first_limited(Rc)
c = 1;
k = find(arrayfun(@(d) ~isempty(d.res), Rc.dir), 1);
assert(~isempty(k), 'No direction with a limit.');
end
