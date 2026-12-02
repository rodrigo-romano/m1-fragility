function [runs, dropped] = load_runs_newtool(study_files)
%LOAD_RUNS_NEWTOOL Run table from new-tool (ata-run) study files (build_m1disp_study output).
%
%   [runs, dropped] = load_runs_newtool(study_files)
%
% Concatenates S.runs of every study file (e.g. one per campaign set, ZA or
% configuration), keeps the valid runs, and returns the dropped ones
% separately. Runs present in more than one file (same run_id) are an
% error. NEW TOOL ONLY: never combine with load_runs_s12s13 output.
study_files = string(study_files(:));
runs = table();
for f = study_files.'
    S = load(f, 'runs', 'info');
    T = S.runs;
    T.study = repmat(string(S.info.study), height(T), 1);
    assert(all(strlength(T.code) > 0), '%s: runs without code commit (not a new-tool study file?).', f);
    runs = [runs; T]; %#ok<AGROW>
end
[u, ~, j] = unique(runs.run_id);
dup = u(accumarray(j, 1) > 1);
assert(isempty(dup), 'Run(s) in more than one study file: %s', strjoin(dup, ', '));
dropped = runs(~runs.valid, :);
runs    = runs(runs.valid, :);
for i = 1:height(dropped)
    warning('load_runs_newtool:invalid', 'Dropped invalid run %s (non-finite M1 displacements).', dropped.run_id(i));
end
end
