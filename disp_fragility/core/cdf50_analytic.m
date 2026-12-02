function [F, lam] = cdf50_analytic(dem, dgrid, rp_lo, rp_hi, nbins, T)
% CDF of the 50-yr maximum demand (no tail): P(D50 <= d) = exp(-T lambda(d)),
% where lambda(d) is the annual rate of earthquakes producing D > d.
%
% Moved verbatim from post_process_s13_m1disp.m (local function) into the
% shared analysis core, disp_fragility/core. Do not change without rerunning
% disp_fragility/tests/test_m1disp_core.m (V1-V4 and the S13/S12 regression).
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
