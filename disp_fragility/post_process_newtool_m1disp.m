%% post_process_newtool_m1disp.m
% M1 displacement fragility from new Seismic Tool (seismic-rs ata-run) runs.
% -------------------------------------------------------------------------
% Same method as post_process_s13_m1disp.m (the reference script), through
% the shared core in disp_fragility/core (m1disp_fragility, verified by
% tests/test_m1disp_core.m against the §7 regression values).
%
% DATA FLOW
%   S3 runs -> extract_m1disp_*.m (per-run peaks, study file)
%           -> load_runs_newtool (run table, invalid runs dropped)
%           -> m1disp_fragility (cases -> stripes by rp_yr -> ZA weighting)
% Adding data: list more study files in opt.study_files (new stripes, new
% zenith angles, new configurations). Cases are the unique values of
% opt.group_vars; stripes and ZA groups come from the run table.
%
% DATA LIMITATIONS (current study files; do not drop when quoting results)
%   - Two stripes only: OLE (100 yr) and SLE (2,475 yr), 0.1-sec CS records
%     (AECOM Addendum 2). Nothing between 2 and 100 yr (assumed never to
%     exceed) or beyond 2,475 yr (tail bounds).
%   - ZA 60 only, azimuth 0 only: no ZA weighting yet.
%   - SLE_short_2019_7 diverged in the simulation and is excluded (15 SLE runs).
%   - Displacements are mirror relative to cell, segment frame, gap and
%     gravity offset included (about 12 mm lateral at rest at ZA 60).
%
% UNITS: mm, yr, 1/yr.  REQUIREMENTS: base MATLAB, no toolboxes.

clear; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'core'), fullfile(here, 'adapters'));

%% ===== 0. SETTINGS ======================================================
opt.study_files = fullfile(here, 'data', ["m1disp_study_t04d_z60_2019cs.mat"]);
opt.make_plots  = true;
opt.fig_dir     = fullfile(here, 'figures', 'newtool');   % PDF copies; '' = screen only
opt.save_file   = fullfile(here, 'data', 'm1disp_fragility_newtool.mat');

% Demand directions (columns of the run table) and limits (mm). Working
% assumption (dev context §2): lateral 20 mm, axial 20.5 mm (compression,
% i.e. towards the static support). Lift-off has no agreed limit: NaN =
% statistics only.
opt.dirs = struct( ...
    'name',      {'lateral',  'axial_comp',   'axial_lift'}, ...
    'field',     {'d_lat_mm', 'd_ax_comp_mm', 'd_ax_lift_mm'}, ...
    'limit_mm',  {20,         20.5,           NaN}, ...
    'offset_mm', {0,          0,              0});

% Cases: one demand model per value of these run-table columns. With runs
% at several zenith angles, keep "config" only: the ZAs of a stripe are
% then combined with the weights below. Add "za_deg" to get one result per
% zenith angle instead.
opt.group_vars = "config";
opt.za_weights = struct('deg', [0 30 60], 'w', [7 3 2]/12);   % source to confirm

% Demand model: primary model, and the others reported as sensitivity.
opt.model  = 'lognormal';
opt.models_sensitivity = {'normal'};
opt.cov_rr = 0;
opt.interp = 'pchip';
opt.rp_lo  = [];      % [] = first stripe of each case
opt.rp_hi  = [];      % [] = last stripe of each case
opt.nbins  = 4000;
opt.T_life = 50;

% Monte Carlo verification
opt.run_mc  = true;
opt.mc_Nsim = 1e5;
opt.mc_seed = 20261202;

%% ===== 1. LOAD RUNS =====================================================
[runs, dropped] = load_runs_newtool(opt.study_files);
fprintf('%d valid runs from %d study file(s); %d dropped as invalid\n', ...
    height(runs), numel(opt.study_files), height(dropped));

%% ===== 2-4. STRIPES, DEMAND MODELS, HAZARD CONVOLUTION ===================
R = m1disp_fragility(runs, opt);
m1disp_report(R, opt, sprintf('M1 displacement fragility, new tool (%s)', strjoin(unique(runs.study), '; ')));

sens = struct();
for i = 1:numel(opt.models_sensitivity)
    o = opt;  o.model = opt.models_sensitivity{i};
    sens.(o.model) = m1disp_fragility(runs, o);
    fprintf('Sensitivity, model = %s: P50 %% [tail 0 / tail at last stripe / tail = 1]\n', o.model);
    for c = 1:numel(sens.(o.model))
        for k = 1:numel(sens.(o.model)(c).dir)
            r = sens.(o.model)(c).dir(k).res;
            if isempty(r), continue; end
            fprintf('  %-20s %-11s %.4f / %.4f / %.4f\n', sens.(o.model)(c).name, ...
                sens.(o.model)(c).dir(k).name, 100*[r.P50 r.P50_tail_last r.P50_tail_one]);
        end
    end
end

%% ===== 5. VERIFICATION ==================================================
[ver_ok, R] = m1disp_verify(R, opt);

%% ===== 6. PLOTS AND SAVE ================================================
if opt.make_plots, m1disp_plots(R, opt, 0, opt.fig_dir); end
if ~isempty(opt.save_file)
    save(opt.save_file, 'opt', 'R', 'sens', 'runs', 'dropped', 'ver_ok');
    fprintf('Saved %s\n', opt.save_file);
end
