function D50 = mc_lifetime_max(dem, rp_lo, rp_hi, T, Nsim)
% Monte Carlo of Nsim consecutive lifetimes of T years. Independent of the
% binned integral: earthquake times form a Poisson process (exponential
% inter-arrival times) and each earthquake's return period is drawn
% continuously from the hazard, using P(RP > r | event) proportional to
% 1/r - 1/rp_hi. Lifetimes with no event get 0 (no exceedance).
%
% Moved verbatim from post_process_s13_m1disp.m (local function) into the
% shared analysis core, disp_fragility/core. Do not change without rerunning
% disp_fragility/tests/test_m1disp_core.m (V1-V4 and the S13/S12 regression).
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
