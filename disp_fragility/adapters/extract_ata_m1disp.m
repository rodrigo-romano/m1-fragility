function done = extract_ata_m1disp(run_dirs, out_dir, varargin)
%EXTRACT_ATA_M1DISP Per-run M1 displacement peaks files (step A).
%
%   done = extract_ata_m1disp(run_dirs, out_dir)
%   done = extract_ata_m1disp(run_dirs, out_dir, 'overwrite', true)
%
% For each ata-run folder in run_dirs (string array), calls read_ata_m1disp
% (peaks only, no histories) and saves the result as
%   <out_dir>/m1disp_<campaign>_<record>.mat   (variable R)
% Runs whose file already exists are skipped unless 'overwrite' is true, so
% an interrupted extraction can be restarted. A run that fails is reported
% and skipped; done(i) is true when run i has a file at the end.

p = inputParser;
p.addParameter('overwrite', false);
p.addParameter('verbose', true);
p.parse(varargin{:});
o = p.Results;

run_dirs = string(run_dirs(:));
if ~isfolder(out_dir), mkdir(out_dir); end
n = numel(run_dirs);
done = false(n, 1);
t_all = tic;
for i = 1:n
    pp = split(strip(run_dirs(i), 'right', filesep), filesep);   % not fileparts: names may contain '.'
    rec = pp(end);  campaign = pp(end-1);
    f_out = fullfile(out_dir, sprintf('m1disp_%s_%s.mat', campaign, rec));
    if isfile(f_out) && ~o.overwrite
        fprintf('[%2d/%d] %s/%s: exists, skipped\n', i, n, campaign, rec);
        done(i) = true;
        continue
    end
    fprintf('[%2d/%d] %s/%s: reading ...\n', i, n, campaign, rec);
    t_run = tic;
    try
        R = read_ata_m1disp(run_dirs(i), 'keep_th', false, 'verbose', false);
        R.meta.extracted = string(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss'));
        R.meta.reader = "read_ata_m1disp.m";
        save(f_out, 'R', '-v7');
        done(i) = true;
        d = dir(fullfile(run_dirs(i), 'nonlinear.f32'));
        el = toc(t_run);
        fprintf('[%2d/%d] %s/%s: done, T = %.1f s, %.1f GB in %.0f s (%.0f MB/s); max lateral %.2f mm\n', ...
            i, n, campaign, rec, R.meta.t_end, d.bytes/1e9, el, d.bytes/1e6/el, ...
            1e3*max(arrayfun(@(s) max(s.ulat_max), R.seg)));
    catch err
        fprintf(2, '[%2d/%d] %s/%s: FAILED: %s\n', i, n, campaign, rec, err.message);
    end
end
fprintf('Extraction: %d of %d runs available, %.1f min\n', nnz(done), n, toc(t_all)/60);
end
