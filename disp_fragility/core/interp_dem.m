function y = interp_dem(dem, logrp, field)
% Interpolate the stripe mean ('m') or dispersion ('s') in log10(RP).
% Interpolation only: outside the stripes the result is an error, because
% the data say nothing there (MATLAB's pchip would otherwise extrapolate).
%
% Moved verbatim from post_process_s13_m1disp.m (local function) into the
% shared analysis core, disp_fragility/core. Do not change without rerunning
% disp_fragility/tests/test_m1disp_core.m (V1-V4 and the S13/S12 regression).
y = interp1(dem.logrp, dem.(field), logrp, dem.interp, NaN);
tol = 1e-9;
y(logrp >= dem.logrp(end) - tol & logrp <= dem.logrp(end) + tol) = dem.(field)(end);
y(logrp >= dem.logrp(1)   - tol & logrp <= dem.logrp(1)   + tol) = dem.(field)(1);
assert(~any(isnan(y(:))), 'Demand requested outside the stripe range (no extrapolation).');
if strcmp(field, 's')
    assert(all(y(:) >= 0), 'Interpolated dispersion is negative.');
end
end
