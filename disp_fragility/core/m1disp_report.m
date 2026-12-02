function m1disp_report(R, opt, title_str)
%M1DISP_REPORT Print the results of m1disp_fragility (as section 5 of post_process_s13_m1disp.m).
fprintf('\n%s\nmodel = %s, cov_rr = %.2f, %d bins, lifetime %g yr\n', ...
    title_str, opt.model, opt.cov_rr, opt.nbins, opt.T_life);
for c = 1:numel(R)
    Rc = R(c);
    fprintf('\n== Case: %s   (hazard range %g-%g yr)\n', Rc.name, Rc.rp_lo, Rc.rp_hi);
    disp(Rc.stripes)
    for k = 1:numel(Rc.dir)
        d = Rc.dir(k);
        fprintf('  %-10s RP (yr):           %s\n', d.name, sprintf('%9g', Rc.rp));
        fprintf('             mean / sd (mm):    %s\n', sprintf('  %6.2f/%-5.2f', [d.stats.mean; d.stats.sd]));
        fprintf('             max run (mm):      %s\n', sprintf('%9.2f', d.stats.max));
        if isempty(d.res)
            fprintf('             (no limit: statistics only)\n');
            continue
        end
        r = d.res;
        if strcmp(opt.model, 'lognormal')
            fprintf('             median (mm):       %s\n', sprintf('%9.2f', exp(d.dem.m)));
            fprintf('             beta (ln units):   %s\n', sprintf('%9.3f', d.dem.s));
        end
        fprintf('             P(D > %.1f | stripe): %s\n', d.limit_mm, sprintf('%9.2e', r.p_stripe));
        fprintf('             P50 (%%): tail 0: %.4f | tail at P(D>L|%g yr): %.4f | tail = 1: %.4f\n', ...
            100*r.P50, Rc.rp_hi, 100*r.P50_tail_last, 100*r.P50_tail_one);
        if Rc.rp_lo < 1000 && Rc.rp_hi > 1000 && r.lamF > 0
            fprintf('             share of lambda_F from RP > 1000 yr (within range): %.0f%%\n', ...
                100*(1 - interp1(r.logrp_c, r.deagg, 3, 'linear', 'extrap')));
        end
    end
    fprintf('  any limited direction, P50 bounds (tail 0): %.4f%% to %.4f%%\n', ...
        100*Rc.union.P50_lo, 100*Rc.union.P50_hi);
end
fprintf('\n');
end
