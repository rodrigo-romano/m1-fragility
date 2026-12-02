%MAKE_SLIDE_FIGURES Figures for slides/m1disp_newtool_results.tex.
%
% Inputs (run post_process_newtool_m1disp.m first):
%   data/m1disp_fragility_newtool.mat         results (R, opt, runs, dropped)
%   data/record_props_t04d_z60_2019cs.csv      record properties (tools/record_props.py)
%   data/m1disp_t04d_z60_2019cs/m1disp_*.mat   per-run files (static offsets at t = 0)
% Output: slides/figs/*.pdf (slide-only figures), and numbers printed for the slide text.
% The core result figures (m1disp_fig1-5) are not redrawn here: the slides take them from
% figures/newtool/, written by post_process_newtool_m1disp.m.
% New-tool data only. Base MATLAB.

clear; close all;
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(fullfile(root, 'core'));
fdir = fullfile(here, 'figs');
if ~isfolder(fdir), mkdir(fdir); end

L = load(fullfile(root, 'data', 'm1disp_fragility_newtool.mat'));
runs = L.runs;  R = L.R;  opt = L.opt;
P = readtable(fullfile(root, 'data', 'record_props_t04d_z60_2019cs.csv'), 'TextType', 'string');

%% Hazard curve, AECOM Addendum 2 Table 4-1, T = 0.10 s (Vs30 = 1500 m/s)
sa  = [0.014 0.021 0.035 0.0525 0.07 0.105 0.14 0.175 0.21 0.28 0.35 0.42 0.49 0.56 0.7 1.05 1.4 1.75 2.1 2.8];
afe = [2.02 1.35 0.755 0.448 0.299 0.160 0.0994 0.0672 0.0481 0.0276 0.0176 0.0119 0.00849 0.00626 ...
       0.00367 0.00127 5.44e-4 2.67e-4 1.43e-4 4.91e-5];
rp_of = @(x) 1 ./ exp(interp1(log(sa), log(afe), log(x)));
f = figure(11); setsize(f, 16, 11);
loglog(sa, 1 ./ afe, 'k-', 'LineWidth', 1.2); hold on; grid on;
xs = [0.455 1.537];  plan = [0.455*1.87 1.537*1.25];
patch([0.455 1.537 1.537 0.455], [1 1 1e5 1e5], [0.85 0.93 1], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
patch([1.537 3 3 1.537], [1 1 1e5 1e5], [1 0.88 0.85], 'EdgeColor', 'none', 'FaceAlpha', 0.6);
loglog(sa, 1 ./ afe, 'k-', 'LineWidth', 1.2);
h1 = loglog(xs, rp_of(xs), 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 7);
h2 = loglog(plan, rp_of(plan), 'bo', 'MarkerSize', 7, 'LineWidth', 1.2);
text(0.47, 60, 'OLE: 0.455 g, 100 yr', 'HorizontalAlignment', 'left');
text(1.45, 2475, 'SLE: 1.537 g, 2,475 yr  ', 'HorizontalAlignment', 'right');
text(0.8, 3e4, {'covered by', 'interpolation'}, 'HorizontalAlignment', 'center', 'Color', [0 0 0.6]);
text(2.1, 3e4, {'tail:', 'no data'}, 'HorizontalAlignment', 'center', 'Color', [0.6 0 0]);
xlim([0.1 3]); ylim([1 1e5]);
xlabel('Sa(0.1 s, 5%), RotD50 (g)'); ylabel('Return period (yr)');
legend([h1 h2], {'stripes run (this dataset)', 'planned stripes (OLE x1.87, SLE x1.25)'}, ...
    'Location', 'northoutside', 'NumColumns', 1);
fprintf('Planned stripes: OLE x1.87 -> %.0f yr, SLE x1.25 -> %.0f yr\n', rp_of(plan));
save_pdf(f, fdir, 'hazard_stripes');

%% Record properties per stripe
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
    ax(i) = gca; %#ok<SAGROW>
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

%% Per-record demands
[tf, ip] = ismember(runs.record_id, P.record);  assert(all(tf));
runs.num = P.num(ip);  runs.pgah = P.pgah(ip);  runs.pgav = P.pga_z_g(ip);  runs.dur = P.dur_s(ip);
f = figure(13); setsize(f, 30, 11); ax = gobjects(1, 3);
dn = {'d_lat_mm', 'd_ax_comp_mm', 'd_ax_lift_mm'};
tl = {'Lateral', 'Axial, towards the support', 'Axial, away from the support (lift-off)'};
lim = [20 20.5 NaN];  s0 = [st.lat st.comp NaN];
for i = 1:3
    subplot(1, 3, i); hold on; grid on; h = gobjects(0);
    for s = ["OLE", "SLE"]
        m = runs.stripe == s;
        h(end+1) = plot(runs.num(m), runs.(dn{i})(m), 'o', 'Color', colr(s), 'MarkerFaceColor', colr(s)); %#ok<SAGROW>
    end
    yl = ylim;
    for j = 1:height(L.dropped)
        n = double(extractAfter(L.dropped.record_id(j), "2019_"));
        h(end+1) = plot(n, yl(1) + 0.03*diff(yl), 'kx', 'MarkerSize', 10, 'LineWidth', 1.5); %#ok<SAGROW>
    end
    nm = {'OLE (100 yr)', 'SLE (2,475 yr)', 'SLE 7: diverged, excluded'};
    if isfinite(lim(i)), h(end+1) = yline(lim(i), 'k--'); nm{end+1} = 'limit'; end %#ok<SAGROW>
    if isfinite(s0(i)), h(end+1) = yline(s0(i), 'k:'); nm{end+1} = 'at rest (t = 0)'; end %#ok<SAGROW>
    xlabel('Record number'); ylabel('Peak displacement (mm)'); title(tl{i});
    xlim([0.3 16.7]); set(gca, 'XTick', 1:16);
    if isfinite(lim(i)), ylim([min(ylim) lim(i) + 1]); end
    ax(i) = gca;
    if i == 1, hl = h; nml = nm(1:numel(h)); end
end
legend_above(f, ax, nml, hl);
save_pdf(f, fdir, 'run_demands');

%% Demand vs vertical and horizontal PGA
f = figure(14); setsize(f, 30, 10.5); ax = gobjects(1, 3);
xv = {'pgah', 'pgav', 'pgav'};  yv = {'d_lat_mm', 'd_lat_mm', 'd_ax_comp_mm'};
xn = {'Peak horizontal acceleration (g)', 'Peak vertical acceleration (g)', 'Peak vertical acceleration (g)'};
yn = {'Peak lateral (mm)', 'Peak lateral (mm)', 'Peak axial, towards support (mm)'};
for i = 1:3
    subplot(1, 3, i); hold on; grid on;
    for s = ["OLE", "SLE"]
        m = runs.stripe == s;
        plot(runs.(xv{i})(m), runs.(yv{i})(m), 'o', 'Color', colr(s), 'MarkerFaceColor', colr(s));
    end
    m = runs.record_id == "SLE_short_2019_15";
    text(runs.(xv{i})(m), runs.(yv{i})(m), '  SLE 15', 'VerticalAlignment', 'middle');
    xlabel(xn{i}); ylabel(yn{i});
    ax(i) = gca;
end
legend_above(f, ax, {'OLE', 'SLE'});
save_pdf(f, fdir, 'demand_vs_pga');
fprintf('SLE correlation coefficients (all 15 / without SLE 15):\n');
for i = 1:3
    m = runs.stripe == "SLE";  m2 = m & runs.record_id ~= "SLE_short_2019_15";
    c1 = corrcoef(runs.(xv{i})(m), runs.(yv{i})(m));  c2 = corrcoef(runs.(xv{i})(m2), runs.(yv{i})(m2));
    fprintf('  %s vs %s: %.2f / %.2f\n', yv{i}, xv{i}, c1(2), c2(2));
end

%% Peak location (segment) counts
for i = 1:3
    sg = runs.([extractBefore(dn{i}, '_mm') '_seg']);
    fprintf('%s: peak segment counts (1..7) %s\n', dn{i}, mat2str(accumarray(sg, 1, [7 1]).'));
end

%% Lognormal fit check at the SLE stripe: 20 mm in sd units
x = runs.d_lat_mm(runs.stripe == "SLE");
fprintf('SLE lateral: ln-mean %.4f ln-sd %.4f -> 20 mm is %.2f sd above (normal: %.2f sd)\n', ...
    mean(log(x)), std(log(x)), (log(20) - mean(log(x)))/std(log(x)), (20 - mean(x))/std(x));
x = runs.d_ax_comp_mm(runs.stripe == "SLE");
fprintf('SLE axial comp: 20.5 mm is %.2f ln-sd above (normal: %.2f sd)\n', ...
    (log(20.5) - mean(log(x)))/std(log(x)), (20.5 - mean(x))/std(x));

%% Step 3 illustration: interpolated demand model and P(D > L | RP_i), lateral
k = find(strcmp({R(1).dir.name}, 'lat') | strcmp({R(1).dir.name}, 'lateral'), 1);
if isempty(k), k = 1; end
dk = R(1).dir(k);  dem = dk.dem;  res = dk.res;  Llim = dk.limit_mm;
c = res.logrp_c;  m = interp_dem(dem, c, 'm');  sg = interp_dem(dem, c, 's');
rpc = 10.^c;
f = figure(15); setsize(f, 30, 9); ax = gobjects(1, 2);
subplot(1, 2, 1); hold on; grid on;
h = gobjects(1, 6);
h(1) = fill([rpc fliplr(rpc)], [exp(m - 2*sg) fliplr(exp(m + 2*sg))], [0.85 0.88 0.95], 'EdgeColor', 'none');
h(2) = fill([rpc fliplr(rpc)], [exp(m - sg) fliplr(exp(m + sg))], [0.65 0.72 0.88], 'EdgeColor', 'none');
h(3) = plot(rpc, exp(m), 'b-', 'LineWidth', 1.5);
ss = ["OLE", "SLE"];
for j = 1:2
    mm = runs.stripe == ss(j);
    h(3+j) = plot(runs.rp_yr(mm), runs.d_lat_mm(mm), 'o', 'Color', colr(ss(j)), 'MarkerFaceColor', colr(ss(j)), 'MarkerSize', 4);
end
h(6) = yline(Llim, 'k--');
set(gca, 'XScale', 'log'); xlim([80 3000]); ylim([11 21]);
xlabel('Return period (yr)'); ylabel('Peak lateral displacement (mm)');
title('Interpolated demand model');
ax(1) = gca;
subplot(1, 2, 2);
semilogx(rpc, res.p_c, 'b-', 'LineWidth', 1.5); hold on; grid on;
ii = round(linspace(1, numel(c), 9));
semilogx(rpc(ii), res.p_c(ii), 'bs', 'MarkerFaceColor', 'w');
semilogx(10.^dem.logrp, res.p_stripe, 'ko', 'MarkerFaceColor', 'k');
text(rpc(ii(2)), res.p_c(ii(4)), {'squares: 9 of the', '4,000 bin centres RP_i'}, 'VerticalAlignment', 'bottom');
set(gca, 'YScale', 'log'); xlim([80 3000]); ylim([1e-30 1e-3]);
xlabel('Return period (yr)'); ylabel('P(D > L | RP)');
title('P(D > L | RP_i), lateral, L = 20 mm');
ax(2) = gca;
legend_left(f, ax, {'exp(m_{ln} \pm 2 s_{ln})', 'exp(m_{ln} \pm s_{ln})', 'median exp(m_{ln})', 'runs OLE', 'runs SLE', 'limit L'}, h);
save_pdf(f, fdir, 'interp_step3');
fprintf('Lateral m_ln, s_ln at the stripes: %s, %s\n', mat2str(dem.m, 4), mat2str(dem.s, 4));

%% How much the record-to-record spread matters (lognormal, lateral, SLE)
x = log(runs.d_lat_mm(runs.stripe == "SLE"));
for fct = [0.5 1 1.5 2]
    fprintf('SLE lateral, s_ln x %.1f: P(D > 20) = %.2g\n', fct, 0.5*erfc((log(20) - mean(x))/(fct*std(x))/sqrt(2)));
end
x = runs.d_lat_mm(runs.stripe == "SLE");
fprintf('SLE lateral, normal model: P(D > 20) = %.2g\n', 0.5*erfc((20 - mean(x))/std(x)/sqrt(2)));

% ------------------------------------------------------------------------
function c = colr(s)
if s == "OLE", c = [0 0.45 0.74]; else, c = [0.85 0.33 0.10]; end
end

function setsize(f, w, h)
set(f, 'Units', 'centimeters', 'Position', [2 2 w h], 'PaperUnits', 'centimeters', ...
    'PaperSize', [w h], 'PaperPosition', [0 0 w h], 'Color', 'w', ...
    'DefaultAxesFontSize', 12, 'DefaultTextFontSize', 12, 'DefaultLegendFontSize', 10);
end

function legend_above(f, ax, names, h)
% One horizontal legend for the whole figure, above the axes (outside the plotting area).
if nargin < 4 || isempty(h)
    lg = legend(ax(1), names, 'Orientation', 'horizontal');
else
    lg = legend(ax(1), h(1:numel(names)), names, 'Orientation', 'horizontal');
end
lg.Units = 'normalized';
for a = ax(isgraphics(ax))
    p = a.Position;  a.Position = [p(1) p(2)+0.04 p(3) 0.86*p(4)-0.04];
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
