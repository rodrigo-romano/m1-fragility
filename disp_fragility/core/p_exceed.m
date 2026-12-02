function p = p_exceed(L, m, s, model)
% P(D > L) for a normal or lognormal demand. Uses erfc (no toolbox).
% Works element-wise; L, m, s must be the same size or scalars/compatible.
%
% Moved verbatim from post_process_s13_m1disp.m (local function) into the
% shared analysis core, disp_fragility/core. Do not change without rerunning
% disp_fragility/tests/test_m1disp_core.m (V1-V4 and the S13/S12 regression).
if strcmp(model, 'lognormal'), z = (log(L) - m) ./ s; else, z = (L - m) ./ s; end
p = 0.5 * erfc(z / sqrt(2));
end
