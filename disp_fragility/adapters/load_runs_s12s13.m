function runs = load_runs_s12s13(data_dir)
%LOAD_RUNS_S12S13 Run table from the old-tool S13 + S12(1:6) peaks files (regression data).
%
%   runs = load_runs_s12s13(data_dir)
%
% OLD TOOL, 2018 CMS records: regression reference for the analysis core
% only. Never combine with new-tool runs.
%
% Same data and case map as post_process_s13_m1disp.m (sections 1-2): rows
% 1-42 = S13 cases 1-42, rows 43-48 = S12 cases 1-6; each stripe is 6 runs
% ZA0/az0, ZA0/az45, ZA30/az0, ZA30/az45, ZA60/az0, ZA60/az45.
% Demands (mm): d_lat_mm = max over segments of res.disp.maxr;
% d_ax_unsigned_mm = max over segments of res.disp.maxz (unsigned axial
% peak: compression and lift-off cannot be separated in these files).
S13 = load(fullfile(data_dir, 'S13_peaks.mat'));
S12 = load(fullfile(data_dir, 'S12_peaks.mat'));
assert(isequal(size(S13.res.disp.maxr), [42 7]), 'S13: expected 42 cases x 7 segments');
assert(size(S12.res.disp.maxr, 1) >= 6 && size(S12.res.disp.maxr, 2) == 7, ...
       'S12: expected at least 6 cases x 7 segments');
lat = 1000*max([S13.res.disp.maxr; S12.res.disp.maxr(1:6, :)], [], 2);
ax  = 1000*max([S13.res.disp.maxz; S12.res.disp.maxz(1:6, :)], [], 2);

%            first row  record                   scale  damping  RP (yr)
stripe_def = {  1,  'SLE_CMSshort_4 (S13)',     0.57,   1800,    500;
                7,  'OLE_CMSshort_4 (S13)',     1.00,   1800,    100;
               13,  'RLE_1 (S13)',              1.00,   1800,      2;
               19,  'SLE_CMSshort_4 (S13)',     1.00,      0,   2475;
               25,  'SLE_CMSshort_4 (S13)',     0.57,      0,    500;
               31,  'OLE_CMSshort_4 (S13)',     1.00,      0,    100;
               37,  'RLE_1 (S13)',              1.00,      0,      2;
               43,  'CCSP2010_CMSshort (S12)',  1.00,   1800,   2475 };
za6 = [0 0 30 30 60 60].';  az6 = [0 45 0 45 0 45].';
runs = table();
for i = 1:size(stripe_def, 1)
    rows = stripe_def{i, 1} + (0:5).';
    if rows(1) <= 42, src = "S13"; nr = rows; else, src = "S12"; nr = rows - 42; end
    n = 6;
    runs = [runs; table( ...
        src + "_" + string(nr), repmat(sprintf("damp%d", stripe_def{i, 4}), n, 1), ...
        repmat(string(stripe_def{i, 2}), n, 1), repmat(stripe_def{i, 3}, n, 1), ...
        repmat(stripe_def{i, 5}, n, 1), za6, az6, lat(rows), ax(rows), true(n, 1), ...
        'VariableNames', {'run_id', 'config', 'record_id', 'scale', 'rp_yr', 'za_deg', 'az_deg', ...
        'd_lat_mm', 'd_ax_unsigned_mm', 'valid'})]; %#ok<AGROW>
end
end
