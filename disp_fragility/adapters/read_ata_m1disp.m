function R = read_ata_m1disp(run_dir, varargin)
%READ_ATA_M1DISP M1 mirror-to-cell displacements from an ata-run (seismic-rs) run.
%
%   R = read_ata_m1disp(run_dir)
%   R = read_ata_m1disp(run_dir, 'keep_th', false, 'segments', 1:7, ...)
%
% Reads the M1_<s>_Actuator, M1_<s>_GapAxl and M1_<s>_GapRad connector
% displacements from nonlinear.f32 (needs a run made with --nonlinear) in one
% sequential pass, merges them per node (as merge_m1u in check_m1_disp.m) and
% returns the per-node peaks and, optionally, the time histories.
%
% Data (see s3://gmto.seismic/README.md): nonlinear.f32 is float32,
% little-endian, row-major, one row per output step [t, ch_1 ... ch_N];
% nonlinear.json lists each channel (connector, element, grid, component,
% type, units). Displacements are connector relative displacements in m,
% components 1/2/3 = X/Y/Z (Z = axial). Where the actuator and a static
% support share a DOF the two channels are identical (checked here).
%
% Node ordering: segment 1..7, and within a segment ascending grid ID (the
% order of nonlinear.json). Grid ID 50<s>0<nnnn>: mod(grid, 1e4) is the
% NodeNumber of the LoadspreaderActuatorInfo xlsx.
%
% Options
%   'segments'  segments to read (default 1:7)
%   'keep_th'   keep time histories (default true); peaks are always computed
%   't_win'     [t_start t_end] (s) for peaks and histories (default: all)
%   'chunk_mb'  read chunk size (default 512)
%   'verbose'   progress printout (default true)
%
% Output R
%   .meta    run_dir, record, campaign, export, code commit, model file,
%            earthquake settings, dt, nt, t0, t_end, t_nonfinite (first time
%            with Inf/NaN in the M1 displacements, NaN if none: a finite
%            value means the run diverged and its peaks are not valid)
%   .seg(s)  for each segment read:
%      .grid     [nn x 1] grid IDs;  .nid = mod(grid, 1e4)
%      .has_ss   [nn x 1] static support (GapAxl/GapRad) at the node
%      .has_dof  [nn x 3] DOF present (X, Y, Z); missing DOFs are NaN
%      .src      [nn x 3] source column in nonlinear.f32 (1-based, t = 1)
%      .u0       [nn x 3] first sample in the window (m)
%      .umax/.umin [nn x 3] (m), .tmax/.tmin [nn x 3] (s)
%      .ulat_max [nn x 1] max over time of sqrt(ux^2 + uy^2) (m), .tlat (s)
%      .U        [nt x nn x 3] single, histories (only if keep_th)
%   .t       [nt x 1] time (s) (only if keep_th)

p = inputParser;
p.addParameter('segments', 1:7);
p.addParameter('keep_th', true);
p.addParameter('t_win', []);
p.addParameter('chunk_mb', 512);
p.addParameter('verbose', true);
p.parse(varargin{:});
o = p.Results;

% --- Run metadata ----------------------------------------------------------
f_sum = fullfile(run_dir, 'summary.json');
if ~isfile(f_sum)
    error('read_ata_m1disp:unfinished', '%s: no summary.json, the run did not finish.', run_dir);
end
S  = jsondecode(fileread(f_sum));
J  = jsondecode(fileread(fullfile(run_dir, 'job.json')));
% Path parts by splitting, not fileparts: folder names such as
% SLE_short_2019_7_scale1.25 contain a dot that fileparts takes for an extension.
pp = split(strip(string(run_dir), 'right', filesep), filesep);
rec = pp(end);  campaign = pp(end-1);  export = pp(end-2);
meta = struct();
meta.run_dir    = string(run_dir);
meta.record     = string(J.record);
meta.campaign   = string(campaign);
meta.export     = string(export);
meta.code       = string(S.provenance.code.git_commit);
meta.model      = string(S.provenance.export.meta.files.model);   % e.g. model_z60_50hz.json
meta.connectors = string(S.provenance.export.meta.files.connectors);
meta.earthquake = S.base_acc.manifest.earthquake;   % the record's settings (not export.earthquake)
meta.record_sha256 = string(S.base_acc.manifest.meta.sha256.record);
if rec ~= meta.record
    warning('read_ata_m1disp:name', 'Folder %s holds record %s.', rec, meta.record);
end

% --- Channel map -----------------------------------------------------------
M  = jsondecode(fileread(fullfile(run_dir, 'nonlinear.json')));
nc = M.columns;
ch = M.channels;
con  = string({ch.connector}).';
typ  = string({ch.type}).';
grid = [ch.grid].';
comp = [ch.component].';
col  = (1:numel(ch)).' + 1;                      % +1: column 1 is t
isd  = typ == "disp";

nseg = numel(o.segments);
seg  = struct('id', {}, 'grid', {}, 'nid', {}, 'has_ss', {}, 'has_dof', {}, 'src', {}, 'dup', {});
for k = 1:nseg
    s  = o.segments(k);
    ia = isd & con == sprintf("M1_%d_Actuator", s);
    iz = isd & con == sprintf("M1_%d_GapAxl", s);
    ir = isd & con == sprintf("M1_%d_GapRad", s);
    if ~any(ia) || ~any(iz) || ~any(ir)
        error('read_ata_m1disp:channels', 'M1_%d connectors missing in nonlinear.json.', s);
    end
    g  = unique([grid(ia); grid(iz); grid(ir)]);   % ascending
    nn = numel(g);
    src = nan(nn, 3);  dup = nan(nn, 3);
    % Static support channels first, actuator fills the rest; keep the
    % actuator column of shared DOFs for the consistency check
    for sel = {iz, ir, ia}
        i = sel{1};
        [~, r] = ismember(grid(i), g);
        lin = sub2ind([nn 3], r, comp(i));
        free = isnan(src(lin));
        cc = col(i);
        src(lin(free))  = cc(free);
        dup(lin(~free)) = cc(~free);
    end
    seg(k).id      = s;
    seg(k).grid    = g;
    seg(k).nid     = mod(g, 1e4);
    seg(k).has_ss  = ismember(g, grid(iz));
    seg(k).has_dof = ~isnan(src);
    seg(k).src     = src;
    seg(k).dup     = dup;
end

% Flat list of columns to read: [segment blocks of nn x 3, column-major]
nn_s  = arrayfun(@(x) numel(x.grid), seg);
off   = [0, cumsum(3*nn_s)];
srcv  = cell2mat(arrayfun(@(x) x.src(:), seg(:), 'UniformOutput', false));
dupv  = cell2mat(arrayfun(@(x) x.dup(:), seg(:), 'UniformOutput', false));
have  = ~isnan(srcv);
hdup  = ~isnan(dupv);
nsel  = numel(srcv);

% --- File size and time base ---------------------------------------------
f_bin = fullfile(run_dir, 'nonlinear.f32');
d = dir(f_bin);
if mod(d.bytes, 4*nc) ~= 0
    error('read_ata_m1disp:size', '%s: size %d is not a multiple of %d columns.', f_bin, d.bytes, nc);
end
nt_all = d.bytes / (4*nc);
if nt_all ~= S.transient.outputs
    warning('read_ata_m1disp:nt', '%s: %d rows, summary.json says %d outputs.', f_bin, nt_all, S.transient.outputs);
end

fid = fopen(f_bin, 'r', 'ieee-le');
cleaner = onCleanup(@() fclose(fid));

% --- One pass over the file -----------------------------------------------
nr_chunk = max(1, floor(o.chunk_mb*2^20 / (4*nc)));
if o.keep_th
    Ysel = zeros(nt_all, nsel, 'single');
    tt   = zeros(nt_all, 1);
end
u0 = nan(1, nsel);  umax = -inf(1, nsel);  umin = inf(1, nsel);
tmax = nan(1, nsel); tmin = nan(1, nsel);
latmax = cell(nseg,1); tlat = cell(nseg,1);
for k = 1:nseg, latmax{k} = -inf(1, nn_s(k)); tlat{k} = nan(1, nn_s(k)); end
dup_err = 0;
t_nonfinite = NaN;                               % first sample with Inf/NaN
n_in = 0;  first = true;  t_first = NaN;  t_last = NaN;  dt_out = NaN;
i0 = 0;  tic_r = tic;
while i0 < nt_all
    nr = min(nr_chunk, nt_all - i0);
    B  = fread(fid, [nc, nr], '*single');        % nc x nr: one column per step
    if size(B, 2) ~= nr
        error('read_ata_m1disp:read', '%s: short read at row %d.', f_bin, i0);
    end
    t  = double(B(1, :)).';
    if i0 == 0, dt_out = t(2) - t(1); end
    % Shared-DOF consistency (actuator vs static support)
    if any(hdup)
        dup_err = max(dup_err, max(abs(B(srcv(hdup), :) - B(dupv(hdup), :)), [], 'all'));
    end
    if isempty(o.t_win), iw = true(nr, 1);
    else, iw = t >= o.t_win(1) & t <= o.t_win(2); end
    if any(iw)
        Y = nan(nr, nsel, 'single');
        Y(:, have) = B(srcv(have), :).';
        Y = Y(iw, :);  t = t(iw);  m = numel(t);
        if isnan(t_nonfinite)
            inf_ = find(any(~isfinite(Y(:, have)), 2), 1);
            if ~isempty(inf_), t_nonfinite = t(inf_); end
        end
        if first
            u0 = double(Y(1, :));  t_first = t(1);  first = false;
        end
        t_last = t(end);
        [v, j] = max(Y, [], 1);  up_ = double(v) > umax;
        umax(up_) = v(up_);  tmax(up_) = t(j(up_));
        [v, j] = min(Y, [], 1);  dn_ = double(v) < umin;
        umin(dn_) = v(dn_);  tmin(dn_) = t(j(dn_));
        for k = 1:nseg
            ix = off(k) + (1:nn_s(k));  iy = ix + nn_s(k);
            L  = hypot(double(Y(:, ix)), double(Y(:, iy)));     % NaN where no X/Y
            [v, j] = max(L, [], 1);  up_ = v > latmax{k};
            latmax{k}(up_) = v(up_);  tlat{k}(up_) = t(j(up_));
        end
        if o.keep_th
            Ysel(n_in + (1:m), :) = Y;
            tt(n_in + (1:m)) = t;
        end
        n_in = n_in + m;
    end
    i0 = i0 + nr;
    if ~isempty(o.t_win) && double(B(1, end)) >= o.t_win(2)
        break                                   % past the window: stop reading
    end
    if o.verbose
        el = toc(tic_r);
        fprintf('  %s: %5.1f%%  (%.0f MB/s, %.0f s left)\n', meta.record, 100*i0/nt_all, ...
            i0*4*nc/2^20/el, el*(nt_all - i0)/i0);
    end
end
if n_in == 0
    error('read_ata_m1disp:window', 'No samples inside t_win.');
end
if dup_err > 0
    warning('read_ata_m1disp:dup', '%s: actuator and static-support channels differ by up to %.3g m.', ...
        meta.record, dup_err);
end

% --- Pack -----------------------------------------------------------------
meta.dt = dt_out;  meta.nt = n_in;  meta.t0 = t_first;  meta.t_end = t_last;
meta.nt_file = nt_all;  meta.dup_err = dup_err;
meta.t_nonfinite = t_nonfinite;
if ~isnan(t_nonfinite)
    warning('read_ata_m1disp:nonfinite', ...
        '%s: non-finite M1 displacements from t = %.4f s (the simulation diverged?). Peaks are not valid.', ...
        meta.record, t_nonfinite);
end
umax(~have) = NaN;  umin(~have) = NaN;
R.meta = meta;
for k = 1:nseg
    ix = off(k) + (1:3*nn_s(k));
    sh = [nn_s(k), 3];
    seg(k).u0   = reshape(u0(ix),   sh);
    seg(k).umax = reshape(umax(ix), sh);  seg(k).tmax = reshape(tmax(ix), sh);
    seg(k).umin = reshape(umin(ix), sh);  seg(k).tmin = reshape(tmin(ix), sh);
    lm = latmax{k}.';  lm(lm == -Inf) = NaN;    % -Inf: never set (no X/Y); +Inf is kept
    seg(k).ulat_max = lm;  seg(k).tlat = tlat{k}.';
    if o.keep_th
        seg(k).U = reshape(Ysel(1:n_in, ix), [n_in, nn_s(k), 3]);
    end
end
R.seg = rmfield(seg, 'dup');
if o.keep_th, R.t = tt(1:n_in); end
end
