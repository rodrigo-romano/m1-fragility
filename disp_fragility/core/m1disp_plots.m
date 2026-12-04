function m1disp_plots(R, opt, fig0, out_dir)
%M1DISP_PLOTS Figures of m1disp_fragility results (as section 7 of post_process_s13_m1disp.m).
%   m1disp_plots(R, opt, fig0, out_dir)
%   out_dir (optional): also save each figure as out_dir/m1disp_fig<n>.pdf
%   (vector). Direction labels: opt.dirs(k).label if present, else the name
%   with '_' -> ' '.
%   Legend labels: case names without the parts common to all cases.
%   fig0 + 1  runs (marker per ZA) and stripe mean +/- 1 sd, every direction;
%             with several cases, runs and sd bars for the first case only,
%             stripe means for the others
%   fig0 + 2  fragility P(D > L | RP), limited directions
%   fig0 + 3  50-yr exceedance curves: tail 0 (dotted), at last stripe (solid), = 1 (dashed)
%   fig0 + 4  deaggregation (cumulative share of lambda_F)
%   fig0 + 5  Monte Carlo verification (if m1disp_verify filled .mc)
if nargin < 3 || isempty(fig0), fig0 = 0; end
if nargin < 4, out_dir = ''; end
lab = arrayfun(@(d) strrep(char(d.name), '_', ' '), R(1).dir, 'UniformOutput', false);
if isfield(opt.dirs, 'label')
    for k = 1:numel(opt.dirs), if ~isempty(opt.dirs(k).label), lab{k} = opt.dirs(k).label; end, end
end
co  = lines(max(numel(R), 2));
mk  = containers.Map({0, 30, 60}, {'o', 's', '^'});
nd  = numel(R(1).dir);
lim = find(arrayfun(@(d) isfinite(d.limit_mm), R(1).dir));
names = case_labels([R.name]);
xl = [log10(min([R.rp_lo])) - 0.2, log10(max([R.rp_hi])) + 0.2];

% 1: runs and stripe statistics
newfig(fig0 + 1, nd);  ax1 = gobjects(0);
for k = 1:nd
    subplot(1, nd, k); hold on; h = gobjects(0);
    for c = 1:numel(R)
        d = R(c).dir(k);  x = log10(R(c).rp);
        if c > 1   % other cases (e.g. hazard variants): stripe means only
            h(end+1) = plot(x, d.stats.mean, '-s', 'Color', co(c, :), 'LineWidth', 1.2, ...
                'MarkerFaceColor', co(c, :), 'MarkerSize', 5); %#ok<AGROW>
            continue
        end
        for j = 1:numel(R(c).rp)
            for z = unique(d.za{j}).'
                m = 'd'; if isKey(mk, z), m = mk(z); end
                plot(x(j)*ones(nnz(d.za{j} == z), 1), d.D{j}(d.za{j} == z), m, 'Color', co(c, :), ...
                    'HandleVisibility', 'off');
            end
        end
        h(end+1) = errorbar(x, d.stats.mean, d.stats.sd, '-'); %#ok<AGROW>
        set(h(end), 'Color', co(c, :), 'LineWidth', 1.5);
    end
    if isfinite(R(1).dir(k).limit_mm), plot(xl, R(1).dir(k).limit_mm*[1 1], 'k--'); end
    grid on; xlim(xl);
    xlabel('log_{10}(return period, yr)'); ylabel(sprintf('Peak %s (mm)', lab{k}), 'Interpreter', 'none');
    title({lab{k}, 'o ZA0, s ZA30, \^ ZA60; mean \pm 1 sd'}, 'Interpreter', 'tex', ...
        'FontWeight', 'normal', 'FontSize', 11);
    ax1(k) = gca; h1 = h; %#ok<AGROW>
end
legend_top(ax1, h1, names);

% 2: fragility curves
% (log scale: the probabilities span many decades; zeros are not drawn)
newfig(fig0 + 2, numel(lim));  ax2 = gobjects(0);
for ii = 1:numel(lim)
    k = lim(ii); subplot(1, numel(lim), ii); h = gobjects(0); pmin = 1;
    for c = 1:numel(R)
        r = R(c).dir(k).res;
        if isempty(r.p_c), continue; end
        h(end+1) = loglog(10.^r.logrp_c, r.p_c, '-', 'Color', co(c, :), 'LineWidth', 1.5); hold on; %#ok<AGROW>
        loglog(R(c).rp, r.p_stripe, 'o', 'Color', co(c, :), 'HandleVisibility', 'off');
        pp = [r.p_c(:); r.p_stripe(:)];  pmin = min([pmin; pp(pp > 0)]);
    end
    grid on; xlabel('Return period (yr)'); ylabel('P(D > L | RP)');
    ylim([max(1e-20, pmin/10) 1]); xlim(10.^xl);
    title(sprintf('Fragility, %s, L = %.1f mm', lab{k}, R(1).dir(k).limit_mm), 'Interpreter', 'none');
    ax2(ii) = gca; if ~isempty(h), h2 = h; end %#ok<AGROW>
end
if exist('h2', 'var'), legend_top(ax2, h2, names); end

% 3: 50-yr exceedance curves with tail bounds
newfig(fig0 + 3, numel(lim));  ax3 = gobjects(0);
for ii = 1:numel(lim)
    k = lim(ii); subplot(1, numel(lim), ii); h = gobjects(0);
    lo_d = min(arrayfun(@(Rc) min(Rc.dir(k).stats.mean), R)) - 3;
    hi_d = max(R(1).dir(k).limit_mm, max(arrayfun(@(Rc) max(Rc.dir(k).stats.max), R))) + 8;
    dgrid = linspace(lo_d, hi_d, 151);
    for c = 1:numel(R)
        dem = R(c).dir(k).dem;
        if numel(R(c).rp) < 2, continue; end
        [~, lam] = cdf50_analytic(dem, dgrid, R(c).rp_lo, R(c).rp_hi, opt.nbins, opt.T_life);
        pl = p_exceed(dgrid, dem.m(end), dem.s(end), dem.model);
        P0 = 1 - exp(-opt.T_life*lam);
        P1 = 1 - exp(-opt.T_life*(lam + pl/R(c).rp_hi));
        P2 = 1 - exp(-opt.T_life*(lam + 1/R(c).rp_hi));
        h(end+1) = semilogy(dgrid, 100*P1, '-', 'Color', co(c, :), 'LineWidth', 1.5); hold on; %#ok<AGROW>
        semilogy(dgrid, 100*max(P0, 1e-12), ':', 'Color', co(c, :), 'HandleVisibility', 'off');
        semilogy(dgrid, 100*P2, '--', 'Color', co(c, :), 'HandleVisibility', 'off');
    end
    semilogy(R(1).dir(k).limit_mm*[1 1], [1e-3 1e2], 'k-.', 'HandleVisibility', 'off');
    grid on; ylim([1e-3 1e2]); xlim(dgrid([1 end]));
    xlabel(sprintf('50-yr maximum %s d (mm)', lab{k}), 'Interpreter', 'none');
    ylabel('P(D_{50} > d) (%)');
    title({lab{k}, 'solid: tail at last stripe; dotted: none; dashed: 1'}, 'FontWeight', 'normal', 'FontSize', 11);
    ax3(ii) = gca; if ~isempty(h), h3 = h; end %#ok<AGROW>
end
if exist('h3', 'var'), legend_top(ax3, h3, names); end

% 4: deaggregation
newfig(fig0 + 4, numel(lim));  ax4 = gobjects(0);
for ii = 1:numel(lim)
    k = lim(ii); subplot(1, numel(lim), ii); h = gobjects(0); nm = {};
    for c = 1:numel(R)
        r = R(c).dir(k).res;
        if ~isempty(r.deagg) && r.P50 > 1e-9
            h(end+1) = semilogx(10.^r.logrp_c, 100*r.deagg, '-', 'Color', co(c, :), 'LineWidth', 1.5); hold on; %#ok<AGROW>
            nm{end+1} = names{c}; %#ok<AGROW>
        end
    end
    if isempty(h)
        text(0.5, 0.5, sprintf('P_{50} (no tail) < 10^{-7} %%:\nnothing to deaggregate'), ...
            'Units', 'normalized', 'HorizontalAlignment', 'center');
        set(gca, 'XTick', [], 'YTick', []);
    end
    grid on; xlabel('Return period (yr)'); ylabel('Cumulative share of \lambda_F (%)');
    title(sprintf('Deaggregation, %s (within range)', lab{k}), 'Interpreter', 'none');
    ax4(ii) = gca; if ~isempty(h), h4 = h; nm4 = nm; end %#ok<AGROW>
end
if exist('h4', 'var'), legend_top(ax4, h4, nm4); end

% 5: Monte Carlo verification
has_mc = arrayfun(@(Rc) any(arrayfun(@(d) isfield(d, 'mc') && ~isempty(d.mc), Rc.dir)), R);
if any(has_mc)
    newfig(fig0 + 5, 1); h = gobjects(0);
    for c = find(has_mc)
        kmc = find(arrayfun(@(d) isfield(d, 'mc') && ~isempty(d.mc), R(c).dir), 1);
        d = R(c).dir(kmc);
        h(end+1) = plot(d.mc.dgrid, d.mc.F_an, '-', 'Color', co(c, :), 'LineWidth', 1.5); hold on; %#ok<AGROW>
        plot(d.mc.dgrid, d.mc.F_mc, '.', 'Color', co(c, :), 'HandleVisibility', 'off');
    end
    grid on; xlabel(sprintf('50-yr maximum %s displacement d (mm)', lab{kmc})); ylabel('P(D_{50} \leq d)');
    title('Verification: analytic (lines) vs Monte Carlo (dots)', 'FontWeight', 'normal');
    legend(h, names(has_mc), 'Location', 'southeast', 'Interpreter', 'none');
end

% Export
if ~isempty(out_dir)
    if ~isfolder(out_dir), mkdir(out_dir); end
    for f = 1:5
        if ishandle(fig0 + f)
            print(figure(fig0 + f), fullfile(out_dir, sprintf('m1disp_fig%d.pdf', f)), '-dpdf', '-painters');
        end
    end
end
end

function legend_top(ax, h, names)
% One horizontal legend for the figure, above the panels (outside the plots).
if numel(h) < 2, legend(ax(1), h, names, 'Location', 'northwest', 'Interpreter', 'none'); return; end
lg = legend(ax(1), h, names, 'Orientation', 'horizontal', 'Interpreter', 'none');
lg.Units = 'normalized';
for a = ax(isgraphics(ax))
    p = a.Position;  a.Position = [p(1) p(2) p(3) 0.85*p(4)];
end
lg.Position(1) = 0.5 - lg.Position(3)/2;
lg.Position(2) = 0.995 - lg.Position(4);
end

function lab = case_labels(names)
% Case names "a | b | c" without the parts shared by every case.
parts = cellfun(@(s) strtrim(split(s, '|')), cellstr(names), 'UniformOutput', false);
np = cellfun(@numel, parts);
lab = cellstr(names);
if numel(names) < 2 || any(np ~= np(1)), return; end
P = [parts{:}];                                    % np(1) x ncases
keep = arrayfun(@(i) numel(unique(P(i, :))) > 1, 1:np(1));
if ~any(keep), return; end
lab = arrayfun(@(c) strjoin(P(keep, c).', ' | '), 1:numel(names), 'UniformOutput', false);
end

function newfig(n, npanel)
% Figure sized for export (cm), one panel per direction side by side.
f = figure(n); clf(f);
w = min(32, 4 + 11*npanel);
set(f, 'Units', 'centimeters', 'Position', [2 2 w 12], 'PaperUnits', 'centimeters', ...
    'PaperSize', [w 12], 'PaperPosition', [0 0 w 12], 'Color', 'w', ...
    'DefaultAxesFontSize', 13, 'DefaultTextFontSize', 13, 'DefaultLegendFontSize', 12);
end
