%EXTRACT_M1DISP_T04D_Z60_2019CS_SCALED M1 displacement peaks, scaled 2019 CS stripes on t04d_z60.
%
% Stripes OLE x1.87 and SLE x1.25 (all three axes scaled), same export, model
% and connectors as extract_m1disp_t04d_z60_2019cs.m. Runs made with seismic-rs
% ec58c10 (the x1 stripes: 6262c80); only the run management changed, the
% physics is the same (confirmed by the bucket owner, 4 Dec 2026).
%
% Step A: one peaks file per run (extract_ata_m1disp), from the S3 bucket
%         mounted at ~/mnt. Restartable: runs already extracted are skipped.
%         SLE_short_2019_7_scale1.25 diverged (diverged.json, NaN in SIS_FPI at
%         t = 61.861 s, as the x1 run) and has no summary.json: the reader
%         rejects it and it is reported as not extracted.
% Step B: study file with the run table and per-node peaks (build_m1disp_study).
%
% New-tool data only: do not mix with old-tool results (S12/S13, S91, S97).

clear;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'adapters'));

do_extract = true;   % true: read S3 (step A); false: rebuild step B only
runs_root  = fullfile(getenv('HOME'), 'mnt', 'runs', 't04d_z60');
campaigns  = ["sle_short_2019_scale1.25", "ole_short_2019_scale1.87"];
out_dir    = fullfile(here, 'data', 'm1disp_t04d_z60_2019cs_scaled');
study_file = fullfile(here, 'data', 'm1disp_study_t04d_z60_2019cs_scaled.mat');

opt = struct();
opt.study  = "t04d_z60 2019 CS scaled (sle_short_2019_scale1.25 + ole_short_2019_scale1.87)";
% Field names: matlab.lang.makeValidName(campaign) ('.' -> '_').
opt.stripe = struct('sle_short_2019_scale1_25', "SLEx1.25", 'ole_short_2019_scale1_87', "OLEx1.87");
% Return periods (yr): AECOM Addendum 2, Table 4-1 (T = 0.10 s, Vs30 = 1500 m/s),
% log-log interpolation at the scaled anchors (no extrapolation):
% OLE x1.87: Sa = 0.851 g -> 454 yr;  SLE x1.25: Sa = 1.921 g -> 5,156 yr.
opt.rp_yr  = struct('sle_short_2019_scale1_25', 5156, 'ole_short_2019_scale1_87', 454);
opt.xlsx   = fullfile('/home/rromano/Workspace/toKMLam/FEM_for_Seismic_Tool_Update', ...
    'LoadspreaderActuatorInfo_20260519_withclocking_no_act_if_no_damp.xlsx');

%% Step A (run list from records.txt of each campaign, shortest first)
if do_extract
    run_dirs = strings(0, 1);  sz = [];
    for c = campaigns
        recs = strip(splitlines(fileread(fullfile(runs_root, c, 'records.txt'))));
        recs = recs(strlength(recs) > 0 & ~startsWith(recs, "#"));
        for r = recs.'
            d = fullfile(runs_root, c, r);
            run_dirs(end+1, 1) = d; %#ok<SAGROW>
            f = dir(fullfile(d, 'nonlinear.f32'));
            if isempty(f), sz(end+1, 1) = Inf; else, sz(end+1, 1) = f.bytes; end %#ok<SAGROW>
        end
    end
    [~, io] = sort(sz);
    run_dirs = run_dirs(io);
    fprintf('%d runs, %.0f GB of nonlinear.f32\n', numel(run_dirs), sum(sz(isfinite(sz)))/1e9);
    done = extract_ata_m1disp(run_dirs, out_dir);
    if ~all(done)
        warning('%d run(s) not extracted:\n%s', nnz(~done), strjoin(run_dirs(~done), newline));
    end
end

%% Step B
a = dir(fullfile(out_dir, 'm1disp_*.mat'));
S = build_m1disp_study(string(fullfile({a.folder}, {a.name})), study_file, opt);
disp(S.runs(:, {'run_id', 'valid', 't_nonfinite', 'scale', 'rp_yr', 'T_s', 'd_lat_mm', 'd_lat_seg', 'd_ax_comp_mm', 'd_ax_lift_mm'}))
