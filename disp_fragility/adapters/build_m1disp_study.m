function S = build_m1disp_study(a_files, out_file, opt)
%BUILD_M1DISP_STUDY Study file from per-run M1 displacement peaks files (step B).
%
%   S = build_m1disp_study(a_files, out_file, opt)
%
% a_files: per-run files written by extract_ata_m1disp (variable R).
% opt fields:
%   .study    study label (string)
%   .stripe   struct campaign -> stripe label, e.g. struct('sle_short_2019', "SLE")
%   .rp_yr    struct campaign -> return period (yr) of the stripe (NaN if unknown)
%             Field names are matlab.lang.makeValidName(campaign): a campaign
%             such as sle_short_2019_scale1.25 is looked up as sle_short_2019_scale1_25.
%   .xlsx     LoadspreaderActuatorInfo xlsx (node coordinates), '' to skip
%
% Saved in out_file (and returned):
%   S.runs   table, one row per run (§8.3 of the dev context), lengths in mm:
%            run_id (export/campaign/record, unique across exports),
%            campaign, record_id, valid (false: Inf/NaN in the M1
%            displacements, the run diverged; exclude it), t_nonfinite,
%            stripe, rp_yr, scale, za_deg, az_deg,
%            config, T_s, d_lat_mm (+ seg, grid, t), d_ax_comp_mm (+ seg, grid, t),
%            d_ax_lift_mm (+ seg, grid, t), d_lat_seg_mm / d_ax_comp_seg_mm /
%            d_ax_lift_seg_mm [1 x 7], provenance (export, code, model,
%            connectors, record_sha256, file)
%   S.nodes  table, one row per M1 node: seg, grid, nid, has_ss, has_x/y/z,
%            x_mm, y_mm, z_mm (xlsx, mirror frame)
%   S.pk     per-node peaks [n_runs x n_nodes] (mm, s):
%            ulat_max, tlat; ux/uy/uz_max, ux/uy/uz_min and their times;
%            ux0, uy0, uz0 (first sample, gravity state)
%   S.info   definitions and sources
%
% Demand definitions (displacements are mirror relative to cell, segment
% frame, gap and gravity offset included):
%   d_lat     = max over time and static-support nodes of sqrt(ux^2 + uy^2)
%   d_ax_comp = max over time and static-support nodes of -uz (towards the support)
%   d_ax_lift = max over time and static-support nodes of +uz (away; can be < 0)
% Actuator-only nodes have uz only; they are kept in S.pk but excluded from
% the run demands, which refer to the static-support stroke.

a_files = string(a_files(:));
n = numel(a_files);
assert(n > 0, 'No per-run files.');

% --- Load and check that every run has the same nodes ----------------------
Rs = cell(n, 1);  ok = true(n, 1);
for i = 1:n
    try
        L = load(a_files(i), 'R');
        Rs{i} = L.R;
    catch err
        warning('build_m1disp_study:load', 'Skipped %s: %s', a_files(i), err.message);
        ok(i) = false;
    end
end
a_files = a_files(ok);  Rs = Rs(ok);  n = numel(Rs);
assert(n > 0, 'No readable per-run files.');
seg0 = Rs{1}.seg;
for i = 2:n
    assert(isequal([Rs{i}.seg.id], [seg0.id]), '%s: different segments.', a_files(i));
    for k = 1:numel(seg0)
        assert(isequal(Rs{i}.seg(k).grid, seg0(k).grid) && ...
            isequal(Rs{i}.seg(k).has_dof, seg0(k).has_dof), ...
            '%s: segment %d node/DOF set differs from %s.', a_files(i), seg0(k).id, a_files(1));
    end
end

% --- Node table ----------------------------------------------------------
segs = [seg0.id];
nn   = arrayfun(@(s) numel(s.grid), seg0);
seg_col = repelem(segs(:), nn(:));
grid = vertcat(seg0.grid);
hd   = vertcat(seg0.has_dof);
nodes = table(seg_col, grid, mod(grid, 1e4), vertcat(seg0.has_ss), hd(:,1), hd(:,2), hd(:,3), ...
    'VariableNames', {'seg', 'grid', 'nid', 'has_ss', 'has_x', 'has_y', 'has_z'});
nodes.x_mm = nan(height(nodes), 1);  nodes.y_mm = nodes.x_mm;  nodes.z_mm = nodes.x_mm;
if isfield(opt, 'xlsx') && strlength(string(opt.xlsx)) > 0
    for s = segs
        if s == 7, sh = "Sheet1"; else, sh = "Sheet2"; end   % centre / off-axis
        M = readmatrix(opt.xlsx, 'Sheet', sh);   % [NodeNumber, X, Y, Z, #SS, hasSS, ...] (mm)
        M = M(~isnan(M(:,1)), :);
        ix = find(nodes.seg == s);
        [tf, loc] = ismember(nodes.nid(ix), M(:,1));
        nodes.x_mm(ix(tf)) = M(loc(tf), 2);
        nodes.y_mm(ix(tf)) = M(loc(tf), 3);
        nodes.z_mm(ix(tf)) = M(loc(tf), 4);
        n_ss_bad = nnz(xor(nodes.has_ss(ix(tf)), M(loc(tf), 6) > 0));
        if any(~tf) || n_ss_bad > 0
            warning('build_m1disp_study:xlsx', ...
                'Segment %d: %d node(s) not in %s, %d static-support flag(s) differ from the xlsx.', ...
                s, nnz(~tf), sh, n_ss_bad);
        end
    end
end

% --- Per-node peaks (mm) ---------------------------------------------------
nN = height(nodes);
cat_ = @(R, f) vertcat(R.seg.(f));
pk = struct();
names = ["ulat_max", "tlat"];
for f = names, pk.(f) = nan(n, nN); end
for d = 1:3
    c = 'xyz';
    for f = ["max", "min"]
        pk.(sprintf('u%s_%s', c(d), f)) = nan(n, nN);
        pk.(sprintf('t%s_%s', c(d), f)) = nan(n, nN);
    end
    pk.(sprintf('u%s0', c(d))) = nan(n, nN);
end
for i = 1:n
    R = Rs{i};
    pk.ulat_max(i, :) = 1e3*cat_(R, 'ulat_max');
    pk.tlat(i, :)     = cat_(R, 'tlat');
    umax = cat_(R, 'umax');  umin = cat_(R, 'umin');
    tmax = cat_(R, 'tmax');  tmin = cat_(R, 'tmin');  u0 = cat_(R, 'u0');
    for d = 1:3
        c = 'xyz';
        pk.(sprintf('u%s_max', c(d)))(i, :) = 1e3*umax(:, d);
        pk.(sprintf('u%s_min', c(d)))(i, :) = 1e3*umin(:, d);
        pk.(sprintf('t%s_max', c(d)))(i, :) = tmax(:, d);
        pk.(sprintf('t%s_min', c(d)))(i, :) = tmin(:, d);
        pk.(sprintf('u%s0', c(d)))(i, :)    = 1e3*u0(:, d);
    end
end

% --- Run table ---------------------------------------------------------------
ss  = nodes.has_ss.';
nseg = numel(segs);
runs = table();
for i = 1:n
    m = Rs{i}.meta;
    za = str2double(regexp(m.model, '_z(\d+)', 'tokens', 'once'));
    stripe = "";  rp = NaN;
    fc = matlab.lang.makeValidName(m.campaign);   % e.g. ole_short_2019_scale1.87 -> ..._scale1_87
    if isfield(opt, 'stripe') && isfield(opt.stripe, fc), stripe = string(opt.stripe.(fc)); end
    if isfield(opt, 'rp_yr')  && isfield(opt.rp_yr,  fc), rp = opt.rp_yr.(fc); end
    % Valid run: every M1 peak finite (a diverged simulation gives Inf/NaN)
    hd_all = [nodes.has_x, nodes.has_y, nodes.has_z].';
    pk_i = [pk.ux_max(i, :); pk.uy_max(i, :); pk.uz_max(i, :); ...
            pk.ux_min(i, :); pk.uy_min(i, :); pk.uz_min(i, :)];
    valid = all(isfinite(pk_i([hd_all; hd_all])));
    t_nf = NaN;
    if isfield(m, 't_nonfinite'), t_nf = m.t_nonfinite; end
    [dl, jl]  = max_ss(pk.ulat_max(i, :), ss);
    [dc, jc]  = max_ss(-pk.uz_min(i, :), ss);
    [dlf, jf] = max_ss(pk.uz_max(i, :), ss);
    [sl, sc, sf] = deal(nan(1, nseg));
    for k = 1:nseg
        sk = ss & nodes.seg.' == segs(k);
        sl(k) = max(pk.ulat_max(i, sk));
        sc(k) = max(-pk.uz_min(i, sk));
        sf(k) = max(pk.uz_max(i, sk));
    end
    row = table( ...
        m.export + "/" + m.campaign + "/" + m.record, m.campaign, m.record, valid, t_nf, stripe, rp, ...
        m.earthquake.scale, za, m.earthquake.rotation, ...
        erase(erase(m.connectors, ".json"), "connectors_"), m.t_end, ...
        dl, nodes.seg(jl), nodes.grid(jl), pk.tlat(i, jl), ...
        dc, nodes.seg(jc), nodes.grid(jc), pk.tz_min(i, jc), ...
        dlf, nodes.seg(jf), nodes.grid(jf), pk.tz_max(i, jf), ...
        sl, sc, sf, ...
        m.export, m.code, m.model, m.connectors, m.record_sha256, a_files(i), ...
        'VariableNames', {'run_id', 'campaign', 'record_id', 'valid', 't_nonfinite', 'stripe', 'rp_yr', ...
        'scale', 'za_deg', 'az_deg', 'config', 'T_s', ...
        'd_lat_mm', 'd_lat_seg', 'd_lat_grid', 'd_lat_t', ...
        'd_ax_comp_mm', 'd_ax_comp_seg', 'd_ax_comp_grid', 'd_ax_comp_t', ...
        'd_ax_lift_mm', 'd_ax_lift_seg', 'd_ax_lift_grid', 'd_ax_lift_t', ...
        'd_lat_seg_mm', 'd_ax_comp_seg_mm', 'd_ax_lift_seg_mm', ...
        'export', 'code', 'model', 'connectors', 'record_sha256', 'file'});
    runs = [runs; row]; %#ok<AGROW>
end

% --- Info and save ----------------------------------------------------------
info = struct();
info.study   = string(opt.study);
info.created = string(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss'));
info.units   = "lengths mm, times s";
info.frame   = "mirror relative to cell, segment frame (x, y lateral; z axial, negative towards the static support); gap and gravity offset included";
info.demands = ["d_lat = max_t,SS nodes sqrt(ux^2+uy^2)"; ...
                "d_ax_comp = max_t,SS nodes (-uz)"; ...
                "d_ax_lift = max_t,SS nodes (+uz), may be negative"];
info.pk_note = "S.pk: all nodes; actuator-only nodes have uz only (ux, uy, ulat NaN)";
info.rp_note = "rp_yr per stripe from opt.rp_yr; see the driver script";
info.source_files = a_files;
S = struct('runs', runs, 'nodes', nodes, 'pk', pk, 'info', info);
save(out_file, '-struct', 'S', '-v7');
fprintf('Study file %s: %d runs, %d nodes\n', out_file, n, nN);
end

function [v, j] = max_ss(x, ss)
% Max of x over the static-support nodes; j indexes all nodes.
x(~ss) = -Inf;
[v, j] = max(x);
end
