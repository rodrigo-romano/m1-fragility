function [mu, sg] = summary_mm(dem)
% Stripe summary in mm for plotting (mean +/- sd, or median and a
% symmetric approximation of the lognormal spread).
%
% Moved verbatim from post_process_s13_m1disp.m (local function) into the
% shared analysis core, disp_fragility/core. Do not change without rerunning
% disp_fragility/tests/test_m1disp_core.m (V1-V4 and the S13/S12 regression).
if strcmp(dem.model, 'lognormal')
    mu = exp(dem.m); sg = mu .* dem.s;
else
    mu = dem.m; sg = dem.s;
end
end
