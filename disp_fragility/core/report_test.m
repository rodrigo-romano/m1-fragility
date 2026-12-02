function pass = report_test(name, got, expected, reltol)
% Moved verbatim from post_process_s13_m1disp.m (local function) into the
% shared analysis core, disp_fragility/core. Do not change without rerunning
% disp_fragility/tests/test_m1disp_core.m (V1-V4 and the S13/S12 regression).
err  = abs(got - expected) / max(abs(expected), 1e-8);   % absolute floor for ~0 results
pass = err <= reltol;
fprintf('  %-60s got %.6g, expected %.6g, rel. err %.1e  %s\n', name, got, expected, err, pf_str(pass));
end
