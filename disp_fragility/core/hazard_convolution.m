function r = hazard_convolution(dem, L, rp_lo, rp_hi, nbins, T)
% Annual failure rate lambda_F = integral of P(D > L | RP) over the hazard,
% midpoint rule in log10(RP). dlambda is the rate of earthquakes whose
% return period falls in each bin: 1/RP_left - 1/RP_right (1/yr).
%
% Moved verbatim from post_process_s13_m1disp.m (local function) into the
% shared analysis core, disp_fragility/core. Do not change without rerunning
% disp_fragility/tests/test_m1disp_core.m (V1-V4 and the S13/S12 regression).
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
