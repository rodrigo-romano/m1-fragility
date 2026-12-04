function rp2 = hazard_rp_shift(rp, sa_factor, rp_ref)
%HAZARD_RP_SHIFT Return period of a stripe under a hazard curve shifted in Sa.
%
%   rp2 = hazard_rp_shift(rp, sa_factor)           constant factor
%   rp2 = hazard_rp_shift(rp, sa_factor, rp_ref)   factor varying with RP
%
% A stripe has return period rp on the mean hazard curve (AECOM Addendum 2,
% Table 4-1, T = 0.1 s), i.e. intensity Sa_s = Sa_mean(rp). The variant curve
% has, at each return period RP, Sa_var(RP) = f(RP) * Sa_mean(RP): a fractile
% of Sa at a fixed rate, as in AECOM's fractile UHS (Addendum 2, Tables 5-1,
% 5-2). The stripe's return period on the variant curve solves
%   f(rp2) * Sa_mean(rp2) = Sa_s.
% f: constant sa_factor, or interpolated in log10(RP) between the points
% (rp_ref, sa_factor) and held constant outside them (AECOM gives fractiles
% at 100 and 2,475 yr only). sa_factor = 1 returns rp unchanged.
% Log-log interpolation of Table 4-1, no extrapolation beyond it.
if nargin < 3, rp_ref = []; end
if isempty(rp_ref) && isscalar(sa_factor) && sa_factor == 1, rp2 = rp; return; end
[sa, afe] = hazard_aecom_t01();
lrp_tab = sort(log10(1 ./ afe));                         % log10 RP covered by the table
sa_m = @(lrp) exp(interp1(log(afe), log(sa), -lrp * log(10)));   % Sa_mean at RP = 10^lrp
if isempty(rp_ref)
    f = @(lrp) sa_factor + 0*lrp;
else
    lr = log10(rp_ref(:).');  fr = sa_factor(:).';
    f = @(lrp) interp1(lr, fr, min(max(lrp, lr(1)), lr(end)));
end
rp2 = zeros(size(rp));
for i = 1:numel(rp)
    sa_s = sa_m(log10(rp(i)));
    g = @(lrp) log(f(lrp) .* sa_m(lrp)) - log(sa_s);
    lo = lrp_tab(1) + 1e-9;  hi = lrp_tab(end) - 1e-9;   % stay inside the table (round-off)
    assert(isfinite(sa_s) && g(lo) < 0 && g(hi) > 0, ...
        'hazard_rp_shift: RP %g yr maps outside Table 4-1 (no extrapolation).', rp(i));
    rp2(i) = 10^fzero(g, [lo hi]);
end
end
