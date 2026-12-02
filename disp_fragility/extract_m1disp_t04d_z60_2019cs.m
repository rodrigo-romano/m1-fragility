%EXTRACT_M1DISP_T04D_Z60_2019CS M1 displacement peaks, 2019 CS records on t04d_z60.
%
% Step A: one peaks file per run (extract_ata_m1disp), read from the S3
%         bucket mounted at ~/mnt. Restartable: runs already extracted are
%         skipped. About 4 h for the 32 runs (network-bound, ~15-20 MB/s).
% Step B: study file with the run table and per-node peaks
%         (build_m1disp_study). Fast; can be rerun alone (do_extract = false).
%
% New-tool data only (seismic-rs ata-run, export t04d_z60, ZA 60): do not mix
% with old-tool results (S12/S13, S91, S97).

clear;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'adapters'));

do_extract = false;  % true: read S3 (step A); false: rebuild step B only
runs_root  = fullfile(getenv('HOME'), 'mnt', 'runs', 't04d_z60');
campaigns  = ["sle_short_2019", "ole_short_2019"];
out_dir    = fullfile(here, 'data', 'm1disp_t04d_z60_2019cs');
study_file = fullfile(here, 'data', 'm1disp_study_t04d_z60_2019cs.mat');

opt = struct();
opt.study  = "t04d_z60 2019 CS (sle_short_2019 + ole_short_2019)";
opt.stripe = struct('sle_short_2019', "SLE", 'ole_short_2019', "OLE");
% Return period of each stripe (yr). AECOM Addendum 2 (R5, 21 Jan 2020):
% the 0.1-sec sets were scaled so that each record's RotD50 Sa(0.1 s, 5%)
% equals the CMS anchor (§3, Tables 2-3/2-4): SLE 1.537 g, OLE 0.455 g.
% Table 4-1 (T = 0.10 s, Vs30 = 1500 m/s), log-log interpolation:
% SLE AFE = 4.04e-4/yr -> 2,476 yr; OLE AFE = 9.99e-3/yr -> 100 yr.
opt.rp_yr  = struct('sle_short_2019', 2475, 'ole_short_2019', 100);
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
disp(S.runs(:, {'run_id', 'valid', 't_nonfinite', 'T_s', 'd_lat_mm', 'd_lat_seg', 'd_ax_comp_mm', 'd_ax_lift_mm'}))
