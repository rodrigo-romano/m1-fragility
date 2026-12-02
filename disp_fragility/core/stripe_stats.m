function [m, s] = stripe_stats(D, group, w, model, cov_rr)
% Mean and dispersion of one stripe (6 runs), weighting the zenith-angle
% groups by the time spent at each ZA. The total variance of a weighted
% mixture is the weighted within-group variance plus the weighted spread
% of the group means about the overall mean.
%   normal   : statistics of D (mm)
%   lognormal: statistics of ln(D)
%
% Moved verbatim from post_process_s13_m1disp.m (local function) into the
% shared analysis core, disp_fragility/core. Do not change without rerunning
% disp_fragility/tests/test_m1disp_core.m (V1-V4 and the S13/S12 regression).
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
