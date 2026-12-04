%MAKE_SLIDE_FIGURES Figures for slides/m1disp_newtool_results.tex.
%
% Inputs (run post_process_newtool_m1disp.m first):
%   data/m1disp_fragility_newtool.mat         results (R, opt, runs, dropped)
%   data/record_props_t04d_z60_2019cs.csv      record properties of the x1 records (tools/record_props.py)
%   data/m1disp_t04d_z60_2019cs/m1disp_*.mat   per-run files (static offsets at t = 0)
% Output: slides/figs/*.pdf (slide-only figures), and numbers printed for the slide text.
% The core result figures (m1disp_fig1-5) are not redrawn here: the slides take them from
% figures/newtool/, written by post_process_newtool_m1disp.m.
% Scaled stripes (OLEx1.87, SLEx1.25): all three components scaled, so PGAs are the
% x1 values times the scale factor. New-tool data only. Base MATLAB.

clear; close all;
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root, 'core'), fullfile(root, 'adapters'));
fdir = fullfile(here, 'figs');
if ~isfolder(fdir), mkdir(fdir); end

L = load(fullfile(root, 'data', 'm1disp_fragility_newtool.mat'));
R = L.R;  opt = L.opt;
hz = [opt.hazard.name];                                % hazard cases, mean first
runs = L.runs(L.runs.hazard == hz(1), :);              % one copy of the runs (mean-hazard RPs)
P = readtable(fullfile(root, 'data', 'record_props_t04d_z60_2019cs.csv'), 'TextType', 'string');

% Stripes, in RP order, with colours and labels
STR = ["OLE", "OLEx1.87", "SLE", "SLEx1.25"];
rp_m = arrayfun(@(s) unique(runs.rp_yr(runs.stripe == s)), STR);
SLAB = {'OLE', 'OLE \times1.87', 'SLE', 'SLE \times1.25'};
SLAB_RP = arrayfun(@(i) sprintf('%s (%s yr)', SLAB{i}, fmt_int(rp_m(i))), 1:4, 'UniformOutput', false);
XOFF = [-0.27 -0.09 0.09 0.27];                        % x offset per stripe in per-record plots

% Record number, x1 record name and scale of each run
runs.num  = double(extractBetween(runs.record_id + "_", "2019_", "_"));
runs.base = extractBefore(runs.record_id + "_scale", "_scale");

%% Hazard curves: mean (AECOM Addendum 2 Table 4-1, T = 0.10 s) and the shifted variants
[sa, afe] = hazard_aecom_t01();
rp_tab = 1 ./ afe;
rp_of = @(x) 1 ./ exp(interp1(log(sa), log(afe), log(x)));
co = lines(max(numel(R), 2));                         % same colours as the core figures
f = figure(11); setsize(f, 16, 12);
sa_s = [0.455 0.455*1.87 1.537 1.537*1.25];          % stripe intensities (g)
patch([sa_s(1) sa_s(4) sa_s(4) sa_s(1)], [1 1 1e5 1e5], [0.85 0.93 1], 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on;
patch([sa_s(4) 3 3 sa_s(4)], [1 1 1e5 1e5], [1 0.88 0.85], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
hh = gobjects(0);
for c = 1:numel(opt.hazard)
    h = opt.hazard(c);
    if isempty(h.rp_ref), fv = h.sa_factor * ones(size(rp_tab));
    else, fv = interp1(log10(h.rp_ref), h.sa_factor, min(max(log10(rp_tab), log10(h.rp_ref(1))), log10(h.rp_ref(end))));
    end
    lw = 1.2 + 0.8*(c == 1);
    hh(end+1) = loglog(fv .* sa, rp_tab, '-', 'Color', co(c, :), 'LineWidth', lw); %#ok<SAGROW>
    rpc = arrayfun(@(s) unique(L.runs.rp_yr(L.runs.hazard == h.name & L.runs.stripe == s)), STR);
    if c == 1
        hs = loglog(sa_s, rpc, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
    else
        loglog(sa_s, rpc, 'o', 'Color', co(c, :), 'MarkerFaceColor', co(c, :), 'MarkerSize', 4);
    end
end
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
for i = 1:4
    text(sa_s(i)*0.96, rp_m(i), sprintf('%s  ', strrep(SLAB{i}, '\times', 'x')), 'HorizontalAlignment', 'right', 'FontSize', 10);
end
text(0.93, 4e4, {'covered by', 'interpolation'}, 'HorizontalAlignment', 'center', 'Color', [0 0 0.6]);
text(2.45, 4e4, {'tail:', 'no data'}, 'HorizontalAlignment', 'center', 'Color', [0.6 0 0]);
xlim([0.1 3]); ylim([1 1e5]);
xlabel('Sa(0.1 s, 5%), RotD50 (g)'); ylabel('Return period (yr)');
legend([hh hs], [cellstr("hazard: " + hz), {'stripes (mean hazard)'}], 'Location', 'northoutside', 'NumColumns', 3);
save_pdf(f, fdir, 'hazard_stripes');
for c = 1:numel(opt.hazard)
    rpc = arrayfun(@(s) unique(L.runs.rp_yr(L.runs.hazard == hz(c) & L.runs.stripe == s)), STR);
    fprintf('Hazard %-5s: stripe RP %s yr\n', hz(c), mat2str(round(rpc)));
end

%% Record properties per set (x1 records; the scaled stripes use the same records)
P.set = extractBefore(P.record, "_short");
P.num = double(extractAfter(P.record, "2019_"));
P.pgah = max(P.pga_x_g, P.pga_y_g);
f = figure(12); setsize(f, 30, 10); ax = gobjects(1, 3);
lbl = {'Peak horizontal acceleration (g)', 'Peak vertical acceleration (g)', 'Duration (s)'};
fld = {'pgah', 'pga_z_g', 'dur_s'};
for i = 1:3
    subplot(1, 3, i); hold on; grid on;
    for s = ["OLE", "SLE"]
        m = P.set == s;  x = P.num(m) + 0.18*(s == "SLE") - 0.09;
        bar(x, P.(fld{i})(m), 0.35, 'FaceColor', colr(s), 'EdgeColor', 'none');
    end
    xlabel('Record number'); ylabel(lbl{i}); xlim([0.3 16.7]); set(gca, 'XTick', 1:16);
    ax(i) = gca;
end
legend_above(f, ax, {'OLE set, scaled to Sa(0.1 s) = 0.455 g', 'SLE set, scaled to Sa(0.1 s) = 1.537 g'});
save_pdf(f, fdir, 'record_props');
for s = ["OLE", "SLE"]
    m = P.set == s;
    fprintf('%s: PGA_H %.2f-%.2f g (median %.2f); PGA_V %.2f-%.2f g (median %.2f); duration %.0f-%.0f s (total %.0f s); Sa RotD50 median %.3f g\n', ...
        s, min(P.pgah(m)), max(P.pgah(m)), median(P.pgah(m)), min(P.pga_z_g(m)), max(P.pga_z_g(m)), ...
        median(P.pga_z_g(m)), min(P.dur_s(m)), max(P.dur_s(m)), sum(P.dur_s(m)), median(P.sa_rotd50_g(m)));
end

%% Static offsets at t = 0 (rest at ZA 60, before shaking), from one run
a = dir(fullfile(root, 'data', 'm1disp_t04d_z60_2019cs', 'm1disp_ole_short_2019_OLE_short_2019_1.mat'));
S = load(fullfile(a.folder, a.name), 'R');
st = struct('lat', 0, 'comp', 0, 'lift', -Inf);
for k = 1:numel(S.R.seg)
    g = S.R.seg(k);  u = 1e3*g.u0(g.has_ss, :);
    st.lat  = max(st.lat, max(hypot(u(:, 1), u(:, 2))));
    st.comp = max(st.comp, max(-u(:, 3)));
    st.lift = max(st.lift, max(u(:, 3)));
end
fprintf('Static (t = 0, ZA 60): lateral %.2f mm, axial towards support %.2f mm, axial away %.2f mm\n', ...
    st.lat, st.comp, st.lift);

%% Per-record demands (all four stripes)
[tf, ip] = ismember(runs.base, P.record);  assert(all(tf));
runs.pgah = P.pgah(ip) .* runs.scale;  runs.pgav = P.pga_z_g(ip) .* runs.scale;  runs.dur = P.dur_s(ip);
f = figure(13); setsize(f, 30, 11.5); ax = gobjects(1, 3);
dn = {'d_lat_mm', 'd_ax_comp_mm', 'd_ax_lift_mm'};
tl = {'Lateral', 'Axial, towards the support', 'Axial, away from the support (lift-off)'};
lim = [20 20.5 NaN];  s0 = [st.lat st.comp NaN];
for i = 1:3
    subplot(1, 3, i); hold on; grid on; h = gobjects(0);
    for j = 1:4
        m = runs.stripe == STR(j);
        h(end+1) = plot(runs.num(m) + XOFF(j), runs.(dn{i})(m), 'o', 'Color', colr(STR(j)), ...
            'MarkerFaceColor', colr(STR(j)), 'MarkerSize', 4.5); %#ok<SAGROW>
    end
    yl = ylim;
    % SLE 7 diverged at x1 and x1.25 (not in the run table at x1.25: no summary.json)
    h(end+1) = plot(7 + XOFF([3 4]), (yl(1) + 0.03*diff(yl))*[1 1], 'kx', 'MarkerSize', 9, 'LineWidth', 1.5); %#ok<SAGROW>
    nm = [SLAB_RP, {'SLE 7 (x1, x1.25): diverged, excluded'}];
    if isfinite(lim(i)), h(end+1) = yline(lim(i), 'k--'); nm{end+1} = 'limit'; end %#ok<SAGROW>
    if isfinite(s0(i)), h(end+1) = yline(s0(i), 'k:'); nm{end+1} = 'at rest (t = 0)'; end %#ok<SAGROW>
    xlabel('Record number'); ylabel('Peak displacement (mm)'); title(tl{i});
    xlim([0.3 16.7]); set(gca, 'XTick', 1:16);
    if isfinite(lim(i)), ylim([min(ylim) lim(i) + 1]); end
    ax(i) = gca;
    if i == 1, hl = h; nml = nm(1:numel(h)); end
end
legend_above(f, ax, nml, hl, 4);
save_pdf(f, fdir, 'run_demands');

%% Demand vs vertical and horizontal PGA (all four stripes)
f = figure(14); setsize(f, 30, 11); ax = gobjects(1, 3);
xv = {'pgah', 'pgav', 'pgav'};  yv = {'d_lat_mm', 'd_lat_mm', 'd_ax_comp_mm'};
xn = {'Peak horizontal acceleration (g)', 'Peak vertical acceleration (g)', 'Peak vertical acceleration (g)'};
yn = {'Peak lateral (mm)', 'Peak lateral (mm)', 'Peak axial, towards support (mm)'};
for i = 1:3
    subplot(1, 3, i); hold on; grid on; h = gobjects(0);
    for j = 1:4
        m = runs.stripe == STR(j);
        h(end+1) = plot(runs.(xv{i})(m), runs.(yv{i})(m), 'o', 'Color', colr(STR(j)), ...
            'MarkerFaceColor', colr(STR(j)), 'MarkerSize', 4.5); %#ok<SAGROW>
    end
    for r = ["SLE_short_2019_15", "SLE_short_2019_15_scale1.25"]
        m = runs.record_id == r;
        text(runs.(xv{i})(m), runs.(yv{i})(m), '  SLE 15', 'VerticalAlignment', 'middle', 'FontSize', 10);
    end
    if i < 3, yline(20, 'k--'); else, yline(20.5, 'k--'); end
    xlabel(xn{i}); ylabel(yn{i});
    ax(i) = gca;
end
legend_above(f, ax, SLAB, h);
save_pdf(f, fdir, 'demand_vs_pga');
fprintf('Correlation coefficients (all runs / without SLE 15):\n');
for s = ["SLE", "SLEx1.25"]
    for i = 1:3
        m = runs.stripe == s;  m2 = m & runs.base ~= "SLE_short_2019_15";
        c1 = corrcoef(runs.(xv{i})(m), runs.(yv{i})(m));  c2 = corrcoef(runs.(xv{i})(m2), runs.(yv{i})(m2));
        fprintf('  %-8s %s vs %s: %.2f / %.2f\n', s, yv{i}, xv{i}, c1(2), c2(2));
    end
end

%% Peak location (segment) counts
for i = 1:3
    sg = runs.([extractBefore(dn{i}, '_mm') '_seg']);
    fprintf('%s: peak segment counts (1..7) %s\n', dn{i}, mat2str(accumarray(sg, 1, [7 1]).'));
end

%% Lognormal fit check: limits in sd units, per SLE stripe
for s = ["SLE", "SLEx1.25"]
    x = runs.d_lat_mm(runs.stripe == s);
    fprintf('%-8s lateral: median %.2f mm, ln-sd %.4f -> 20 mm is %.2f ln-sd above (normal: %.2f sd); runs > 20 mm: %d of %d\n', ...
        s, exp(mean(log(x))), std(log(x)), (log(20) - mean(log(x)))/std(log(x)), (20 - mean(x))/std(x), nnz(x > 20), numel(x));
    p = 0.5*erfc((log(20) - mean(log(x)))/std(log(x))/sqrt(2));
    fprintf('          P(D > 20) lognormal %.2g; P(at least one of %d runs > 20 mm) %.3f\n', p, numel(x), 1 - (1 - p)^numel(x));
    x = runs.d_ax_comp_mm(runs.stripe == s);
    fprintf('%-8s axial comp: 20.5 mm is %.2f ln-sd above (normal: %.2f sd)\n', s, ...
        (log(20.5) - mean(log(x)))/std(log(x)), (20.5 - mean(x))/std(x));
end

%% Step 3 illustration: interpolated demand model and P(D > L | RP_i), lateral, mean hazard
k = find(string({R(1).dir.name}) == "lateral", 1);
dk = R(1).dir(k);  dem = dk.dem;  res = dk.res;  Llim = dk.limit_mm;
c = res.logrp_c;  m = interp_dem(dem, c, 'm');  sg = interp_dem(dem, c, 's');
rpc = 10.^c;
f = figure(15); setsize(f, 30, 9); ax = gobjects(1, 2);
subplot(1, 2, 1); hold on; grid on;
h = gobjects(1, 8);
h(1) = fill([rpc fliplr(rpc)], [exp(m - 2*sg) fliplr(exp(m + 2*sg))], [0.85 0.88 0.95], 'EdgeColor', 'none');
h(2) = fill([rpc fliplr(rpc)], [exp(m - sg) fliplr(exp(m + sg))], [0.65 0.72 0.88], 'EdgeColor', 'none');
h(3) = plot(rpc, exp(m), 'b-', 'LineWidth', 1.5);
for j = 1:4
    mm = runs.stripe == STR(j);
    h(3+j) = plot(runs.rp_yr(mm), runs.d_lat_mm(mm), 'o', 'Color', colr(STR(j)), 'MarkerFaceColor', colr(STR(j)), 'MarkerSize', 4);
end
h(8) = yline(Llim, 'k--');
set(gca, 'XScale', 'log'); xlim([80 7000]); ylim([11 22]);
xlabel('Return period (yr)'); ylabel('Peak lateral displacement (mm)');
title('Interpolated demand model (mean hazard)');
ax(1) = gca;
subplot(1, 2, 2);
semilogx(rpc, res.p_c, 'b-', 'LineWidth', 1.5); hold on; grid on;
ii = round(linspace(1, numel(c), 11));
semilogx(rpc(ii), res.p_c(ii), 'bs', 'MarkerFaceColor', 'w');
semilogx(10.^dem.logrp, res.p_stripe, 'ko', 'MarkerFaceColor', 'k');
text(rpc(ii(3)), 1e-12, {'squares: 11 of the', '4,000 bin centres RP_i'}, 'VerticalAlignment', 'bottom');
set(gca, 'YScale', 'log'); xlim([80 7000]); ylim([1e-30 1e-1]);
xlabel('Return period (yr)'); ylabel('P(D > L | RP)');
title('P(D > L | RP_i), lateral, L = 20 mm');
ax(2) = gca;
legend_left(f, ax, [{'exp(m_{ln} \pm 2 s_{ln})', 'exp(m_{ln} \pm s_{ln})', 'median exp(m_{ln})'}, ...
    strcat({'runs '}, SLAB), {'limit L'}], h);
save_pdf(f, fdir, 'interp_step3');
fprintf('Lateral m_ln, s_ln at the stripes: %s, %s\n', mat2str(dem.m, 4), mat2str(dem.s, 4));

% ------------------------------------------------------------------------
function c = colr(s)
switch s
    case "OLE",      c = [0 0.45 0.74];
    case "OLEx1.87", c = [0.30 0.75 0.93];
    case "SLE",      c = [0.85 0.33 0.10];
    otherwise,       c = [0.55 0.10 0.10];   % SLEx1.25
end
end

function s = fmt_int(x)
s = sprintf('%d', round(x));
if numel(s) > 3, s = [s(1:end-3) ',' s(end-2:end)]; end
end

function setsize(f, w, h)
set(f, 'Units', 'centimeters', 'Position', [2 2 w h], 'PaperUnits', 'centimeters', ...
    'PaperSize', [w h], 'PaperPosition', [0 0 w h], 'Color', 'w', ...
    'DefaultAxesFontSize', 12, 'DefaultTextFontSize', 12, 'DefaultLegendFontSize', 10);
end

function legend_above(f, ax, names, h, ncol)
% One horizontal legend for the whole figure, above the axes (outside the plotting area).
if nargin < 4 || isempty(h)
    lg = legend(ax(1), names, 'Orientation', 'horizontal');
else
    lg = legend(ax(1), h(1:numel(names)), names, 'Orientation', 'horizontal');
end
if nargin >= 5, lg.NumColumns = ncol; end
lg.Units = 'normalized';
shrink = 0.86 - 0.06*(nargin >= 5);
for a = ax(isgraphics(ax))
    p = a.Position;  a.Position = [p(1) p(2)+0.04 p(3) shrink*p(4)-0.04];
end
lg.Position(1) = 0.5 - lg.Position(3)/2;
lg.Position(2) = 0.995 - lg.Position(4);
set(f, 'Color', 'w');
end

function legend_left(f, ax, names, h)
% One vertical legend for the whole figure, left of the axes (outside the plotting area).
lg = legend(ax(1), h(1:numel(names)), names, 'Orientation', 'vertical');
lg.Units = 'normalized';
x0 = lg.Position(3) + 0.09;          % room for the legend and the first y label
w  = (0.97 - x0 - 0.10) / numel(ax); % 0.10: gap for the second y label
for i = 1:numel(ax)
    ax(i).Position = [x0 + (i-1)*(w + 0.10), 0.16, w, 0.74];
end
lg.Position(1) = 0.01;
lg.Position(2) = ax(1).Position(2) + ax(1).Position(4)/2 - lg.Position(4)/2;
set(f, 'Color', 'w');
end

function save_pdf(f, d, name)
print(f, fullfile(d, [name '.pdf']), '-dpdf', '-painters');
end
