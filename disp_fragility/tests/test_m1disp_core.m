%TEST_M1DISP_CORE Verification of the displacement-fragility core and pipeline.
%
% R1-R3  Regression: the S13 + S12(1:6) old-tool data through load_runs_s12s13
%        + m1disp_fragility must reproduce the reference values of
%        M1_Displacement_Fragility_Dev_Context.md §7 (post_process_s13_m1disp.m,
%        Octave 8.4): normal model, lognormal model, cov_rr = 0.10. Values are
%        P50 in % to 3 decimals, so the tolerance is 0.0006 percentage points.
%        This also exercises the ZA-weighted path (3 ZAs per stripe).
% V1-V4  Known-answer, bin-convergence and Monte Carlo tests (m1disp_verify).
% V5     Single-ZA stripe (the path of the current new-tool data): the
%        stripe model must be the plain sample mean and std of the runs.
%
% Run after any change to disp_fragility/core. Base MATLAB only.

clear;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'core'), fullfile(here, '..', 'adapters'));

runs = load_runs_s12s13('/home/rromano/Workspace/seismic-tool/Results/S12_S13/');
opt = struct();
opt.dirs = struct('name', {'radial', 'axial'}, 'field', {'d_lat_mm', 'd_ax_unsigned_mm'}, ...
                  'limit_mm', {20, 20.5}, 'offset_mm', {0, 0});
opt.group_vars = "config";
opt.za_weights = struct('deg', [0 30 60], 'w', [7 3 2]/12);
opt.interp = 'pchip';  opt.nbins = 4000;  opt.T_life = 50;
opt.run_mc = true;  opt.mc_Nsim = 1e6;  opt.mc_alpha = 0.001;  opt.mc_seed = 20261106;
tol = 6e-4;   % percentage points
ok = true;

%% R1-R3 regression (§7)
%        case        dir  P50 % [tail 0, tail last, tail 1]
ref.normal    = {"damp1800", 1, [ 0.054  0.078  2.053];  "damp1800", 2, [0 0 2.000]; ...
                 "damp0",    1, [27.707 28.794 29.153];  "damp0",    2, [0.500 1.173 2.490]};
ref.lognormal = {"damp1800", 1, [ 0.084  0.116  2.082];  "damp1800", 2, [0 0 2.000]; ...
                 "damp0",    1, [27.692 28.785 29.138];  "damp0",    2, [0.552 1.215 2.541]};
ref.cov10     = {"damp1800", 1, [ 1.788  2.042  3.752];  "damp1800", 2, [0 0 2.000]; ...
                 "damp0",    1, [34.058 34.952 35.376];  "damp0",    2, [1.938 2.758 3.899]};
variants = {'normal', 'normal', 0;  'lognormal', 'lognormal', 0;  'cov10', 'normal', 0.10};
fprintf('Regression vs dev context §7 (S13 + S12(1:6), old tool)\n');
for v = 1:size(variants, 1)
    o = opt;  o.model = variants{v, 2};  o.cov_rr = variants{v, 3};
    R = m1disp_fragility(runs, o);
    rv = ref.(variants{v, 1});
    for i = 1:size(rv, 1)
        c = find([R.name] == rv{i, 1});
        r = R(c).dir(rv{i, 2}).res;
        got = 100*[r.P50 r.P50_tail_last r.P50_tail_one];
        err = max(abs(got - rv{i, 3}));  pass = err <= tol;
        fprintf('  R %-9s %-9s %-7s P50 %% got [%7.3f %7.3f %7.3f] ref [%7.3f %7.3f %7.3f]  %s\n', ...
            variants{v, 1}, rv{i, 1}, R(c).dir(rv{i, 2}).name, got, rv{i, 3}, pf_str(pass));
        ok = ok && pass;
    end
    if v == 1
        R_normal = R;
        % Stripe means and sd, with damping, radial (mm, 2 decimals)
        d = R(1).dir(1).dem;
        pass = max(abs(d.m - [10.24 15.37 17.15 17.68])) <= 0.006 && ...
               max(abs(d.s - [1.13 0.83 1.00 1.02])) <= 0.006;
        fprintf('  R normal  damp1800  radial  stripe mean %s sd %s  %s\n', mat2str(d.m, 4), mat2str(d.s, 3), pf_str(pass));
        ok = ok && pass;
        % Union bounds (no tail): with damping 0.054-0.054 %, no damping 27.707-28.068 %
        u = [R(1).union.P50_lo R(1).union.P50_hi R(2).union.P50_lo R(2).union.P50_hi]*100;
        pass = max(abs(u - [0.054 0.054 27.707 28.068])) <= tol;
        fprintf('  R normal  union bounds %% %s  %s\n', mat2str(u, 5), pf_str(pass));
        ok = ok && pass;
    end
end

%% V1-V4 on the regression data (normal model)
o = opt;  o.model = 'normal';  o.cov_rr = 0;
ok = m1disp_verify(R_normal, o) && ok;

%% V5 single-ZA stripe = plain mean/std
sub = runs(runs.za_deg == 60, :);
R5 = m1disp_fragility(sub, o);
pass = true;
for c = 1:numel(R5)
    for j = 1:numel(R5(c).rp)
        x = R5(c).dir(1).D{j};
        pass = pass && abs(R5(c).dir(1).dem.m(j) - mean(x)) < 1e-12 && abs(R5(c).dir(1).dem.s(j) - std(x)) < 1e-12;
    end
end
fprintf('V5 single-ZA stripe = sample mean/std  %s\n', pf_str(pass));
ok = ok && pass;

fprintf('\nTEST_M1DISP_CORE overall: %s\n', pf_str(ok));
if ~ok, error('test_m1disp_core:fail', 'Some tests failed.'); end
