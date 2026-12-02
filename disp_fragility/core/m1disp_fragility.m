function R = m1disp_fragility(runs, opt)
%M1DISP_FRAGILITY Displacement fragility from a run table (method of post_process_s13_m1disp.m).
%
%   R = m1disp_fragility(runs, opt)
%
% runs: table, one row per run (adapter output, §8.3 of the dev context),
%   with at least the columns rp_yr, za_deg, and the demand columns named
%   in opt.dirs, plus the columns named in opt.group_vars. Optional:
%   run_id, record_id.
%
% Organisation (all derived from the data, nothing hard-coded):
%   case   = one combination of opt.group_vars (default: config). Each case
%            gets its own demand model and fragility.
%   stripe = runs of a case with the same rp_yr.
%   ZA     = within a stripe, runs are grouped by za_deg and the groups
%            weighted by opt.za_weights (time at each zenith angle). A
%            stripe with one ZA uses that ZA alone (weight 1); a stripe
%            missing some of the weighted ZAs renormalises the weights of
%            the ZAs present and warns.
%
% opt fields (defaults in brackets):
%   dirs        struct array: name, field (column of runs), limit_mm (NaN:
%               statistics only, no fragility), offset_mm [0]
%   group_vars  ["config"]
%   za_weights  struct with .deg and .w, e.g. deg = [0 30 60], w = [7 3 2]/12
%   model       ['normal'] or 'lognormal'
%   cov_rr      [0] assumed extra record-to-record CoV (sensitivity only)
%   interp      ['pchip']
%   rp_lo, rp_hi  hazard range (yr) [ [] = first/last stripe of the case ]
%   nbins       [4000];  T_life [50]
%
% R(c): .name, .keys (table row), .rp, .stripes (table: rp_yr, n_runs,
%   n_records, za_deg list, weights), .rp_lo, .rp_hi,
%   .dir(k): name, field, limit_mm, D{j} (mm, per stripe), za{j},
%            dem (core demand model), res (hazard_convolution output plus
%            p_stripe, limit_mm), stats (per stripe mean/sd/max, mm),
%   .union: P50 bounds for "any limited direction" (tail 0): max..sum of lamF.

opt = set_defaults(opt);
need = [opt.group_vars(:); "rp_yr"; "za_deg"; string({opt.dirs.field}).'];
miss = setdiff(need, string(runs.Properties.VariableNames));
assert(isempty(miss), 'Run table lacks column(s): %s', strjoin(miss, ', '));
assert(all(isfinite(runs.rp_yr)), 'rp_yr must be set for every run.');

% Cases in order of first appearance
key = string(runs.(opt.group_vars(1)));
for iv = 2:numel(opt.group_vars)
    key = key + " | " + string(runs.(opt.group_vars(iv)));
end
[ukey, ia] = unique(key, 'stable');

R = struct([]);
for c = 1:numel(ukey)
    T  = runs(key == ukey(c), :);
    rp = unique(T.rp_yr).';                       % ascending
    ns = numel(rp);
    Rc = struct();
    Rc.name = ukey(c);
    Rc.keys = runs(ia(c), opt.group_vars);
    Rc.rp   = rp;
    if isempty(opt.rp_lo), Rc.rp_lo = rp(1);   else, Rc.rp_lo = opt.rp_lo; end
    if isempty(opt.rp_hi), Rc.rp_hi = rp(end); else, Rc.rp_hi = opt.rp_hi; end

    % Stripes and ZA groups
    grp = cell(1, ns);  w = cell(1, ns);  st = table();
    for j = 1:ns
        rows = T.rp_yr == rp(j);
        [zu, ~, g] = unique(T.za_deg(rows));
        [tf, iz] = ismember(zu, opt.za_weights.deg);
        if numel(zu) == 1
            wj = 1;
        else
            assert(all(tf), 'Case %s, RP %g: ZA %s has no weight in opt.za_weights.', ...
                Rc.name, rp(j), mat2str(zu(~tf).'));
            wj = opt.za_weights.w(iz);  wj = wj(:).' / sum(wj);
            if numel(zu) < numel(opt.za_weights.deg)
                warning('m1disp_fragility:za', 'Case %s, RP %g yr: ZA %s only; weights renormalised.', ...
                    Rc.name, rp(j), mat2str(zu.'));
            end
        end
        grp{j} = g(:).';  w{j} = wj;
        nrec = NaN;
        if ismember('record_id', T.Properties.VariableNames)
            nrec = numel(unique(T.record_id(rows)));
        end
        st = [st; table(rp(j), nnz(rows), nrec, string(mat2str(zu.')), string(mat2str(wj, 3)), ...
            'VariableNames', {'rp_yr', 'n_runs', 'n_records', 'za_deg', 'za_w'})]; %#ok<AGROW>
        if nnz(rows) < 2
            warning('m1disp_fragility:n', 'Case %s, RP %g yr: one run only (zero dispersion).', Rc.name, rp(j));
        end
    end
    Rc.stripes = st;

    % Directions
    lam_lim = [];
    for k = 1:numel(opt.dirs)
        d  = opt.dirs(k);
        Dk = struct('name', string(d.name), 'field', string(d.field), 'limit_mm', d.limit_mm);
        Dk.D = cell(1, ns);  Dk.za = cell(1, ns);
        [mu, sd, mx] = deal(nan(1, ns));
        for j = 1:ns
            rows = T.rp_yr == rp(j);
            x = T.(d.field)(rows) + d.offset_mm;
            assert(all(isfinite(x)), 'Case %s, RP %g, %s: non-finite demand (invalid runs?).', Rc.name, rp(j), d.name);
            Dk.D{j} = x(:);  Dk.za{j} = T.za_deg(rows);
            mu(j) = mean(x);  sd(j) = std(x);  mx(j) = max(x);
        end
        Dk.stats = struct('mean', mu, 'sd', sd, 'max', mx);
        Dk.dem = [];  Dk.res = [];
        if isfinite(d.limit_mm)
            [m, s] = deal(zeros(1, ns));
            for j = 1:ns
                [m(j), s(j)] = stripe_stats(Dk.D{j}, grp{j}, w{j}, opt.model, opt.cov_rr);
            end
            dem = struct('logrp', log10(rp), 'm', m, 's', s, 'model', opt.model, 'interp', opt.interp);
            Dk.dem = dem;
            if ns >= 2
                r = hazard_convolution(dem, d.limit_mm, Rc.rp_lo, Rc.rp_hi, opt.nbins, opt.T_life);
            else
                warning('m1disp_fragility:ns', 'Case %s: one stripe, no hazard convolution.', Rc.name);
                r = struct('lamF', NaN, 'P50', NaN, 'P50_tail_last', NaN, 'P50_tail_one', NaN, ...
                    'logrp_c', [], 'p_c', [], 'deagg', []);
            end
            r.limit_mm = d.limit_mm;
            r.p_stripe = p_exceed(d.limit_mm, m, s, opt.model);
            Dk.res = r;
            lam_lim(end+1) = r.lamF; %#ok<AGROW>
        end
        Rc.dir(k) = Dk;
    end
    Rc.union.P50_lo = 1 - exp(-opt.T_life * max(lam_lim));
    Rc.union.P50_hi = 1 - exp(-opt.T_life * sum(lam_lim));
    if isempty(R), R = Rc; else, R(c) = Rc; end
end
end

function opt = set_defaults(opt)
def = struct('group_vars', "config", 'model', 'normal', 'cov_rr', 0, 'interp', 'pchip', ...
    'rp_lo', [], 'rp_hi', [], 'nbins', 4000, 'T_life', 50, ...
    'za_weights', struct('deg', [0 30 60], 'w', [7 3 2]/12));
for f = string(fieldnames(def)).'
    if ~isfield(opt, f), opt.(f) = def.(f); end
end
opt.group_vars = string(opt.group_vars);
for k = 1:numel(opt.dirs)
    if ~isfield(opt.dirs, 'offset_mm') || isempty(opt.dirs(k).offset_mm), opt.dirs(k).offset_mm = 0; end
end
end
