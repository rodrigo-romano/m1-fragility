%VERIFY_RUST_VS_ST_M1DISP M1 displacements: ata-run (Rust) runs vs a Seismic Tool (MATLAB) run.
%
% Reference (MATLAB, imat_fn .mat): t04d_z60_sle01_ss7pct_noit_1e-4, record
% SLE_CMSshort_1, dt 1e-4 s, outputs at 1 kHz.
%
% Test 1 - read_ata_m1disp on SLE_SP01_RevA1 (Rust, --nonlinear):
%   same export, different record, so only the static state at t = 0 can be
%   compared: node and DOF sets, and u(t=0) for every M1 DOF.
% Test 2 - SLE_CMSshort_1 (Rust, same record as the reference, no
%   --nonlinear, so no connector displacements): M1 element forces
%   (forces.f32) vs the reference element force rebuilt from its connector
%   outputs, F_elem = F_net + k_lin*u + b_lin*v (README: nonlinear "force" =
%   element force - k_lin*u - b_lin*v, as recover_connectors.m); and the
%   Above_M1 group displacements.
%
% Needs the i-mat license (reference files) and the S3 bucket mounted at ~/mnt.

clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'adapters'));

ref_dir  = '/home/rromano/Workspace/seismic-t-upd/runs/t04d_z60_sle01_ss7pct_noit_1e-4/dynamic';
mnt      = fullfile(getenv('HOME'), 'mnt');
rust_sp  = fullfile(mnt, 'runs/t04d_z60/sle_sp_reva1/SLE_SP01_RevA1');
rust_cms = fullfile(mnt, 'runs/t04d_z60/sle_cmsshort/SLE_CMSshort_1');
export_m = fullfile(mnt, 'exports/t04d_z60/manifest.json');
segs     = 1:7;
conns    = ["Actuator", "GapAxl", "GapRad"];

%% i-mat license
try
    dt_lic = license_commute('liclist'); dt_lic(1);
catch
    setenv('LSFORCEHOST', 'lm-matlab.maua.br');
    imat_lic_checkin;
end

%% Reference: M1 connector disp, vel, force (net) per segment
ref = struct();
for s = segs
    for c = conns
        nm = sprintf('M1_%d_%s', s, c);
        for ty = ["disp", "vel", "force"]
            S = load(fullfile(ref_dir, 'connectors', nm, sprintf('%s__%s.mat', nm, ty)));
            f = S.(char(fieldnames(S)));
            crd = string(f.ResponseCoord);
            ref.(nm).(ty) = f.ordinate;                       % [nt x nch]
            if ty == "disp"
                ref.(nm).grid = double(extractBefore(crd, strlength(crd) - 1));
                ref.(nm).comp = double(replace(extractAfter(crd, strlength(crd) - 2), ...
                    ["X+", "Y+", "Z+"], ["1", "2", "3"]));
                ref.(nm).t = f(1).Abscissa(:);
            else
                assert(isequal(crd, string(ref.(nm).crd_disp)), '%s %s: coordinate order differs from disp.', nm, ty);
            end
            ref.(nm).crd_disp = crd;
        end
    end
    fprintf('Loaded reference M1_%d\n', s);
end

%% Test 1: SLE_SP01_RevA1 static state vs reference at t = 0
fprintf('\n=== Test 1: read_ata_m1disp(SLE_SP01_RevA1) vs reference, t = 0 ===\n');
R = read_ata_m1disp(rust_sp, 'segments', segs, 'keep_th', false, 'verbose', false, 't_win', [0 0]);
T1 = table();
for k = 1:numel(segs)
    s = segs(k);  g = R.seg(k).grid;  nn = numel(g);
    u_ref = nan(nn, 3);  has_ref = false(nn, 3);  ndup = 0;  dup_err = 0;
    for c = conns
        r = ref.(sprintf('M1_%d_%s', s, c));
        [tf, row] = ismember(r.grid, g);
        assert(all(tf), 'M1_%d_%s: reference grid not in the Rust node list.', s, c);
        lin = sub2ind([nn 3], row, r.comp);
        y0  = r.disp(1, :).';
        old = has_ref(lin);
        dup_err = max([dup_err; abs(u_ref(lin(old)) - y0(old))]);
        ndup = ndup + nnz(old);
        u_ref(lin) = y0;  has_ref(lin) = true;
    end
    same_dofs = isequal(has_ref, R.seg(k).has_dof);
    d = abs(R.seg(k).u0 - u_ref);
    T1 = [T1; table(s, nn, nnz(has_ref), same_dofs, max(abs(u_ref(:)))*1e3, ...
        max(d(:))*1e3, max(d(:))/max(abs(u_ref(:))), dup_err*1e3, ...
        'VariableNames', {'seg', 'nodes', 'dofs', 'same_dofs', 'max_u0_ref_mm', ...
        'max_diff_mm', 'rel_diff', 'ref_dup_diff_mm'})]; %#ok<AGROW>
end
disp(T1)

%% Test 2: SLE_CMSshort_1 element forces and Above_M1 vs reference
fprintf('\n=== Test 2: SLE_CMSshort_1 (Rust) vs reference, full record ===\n');
E   = jsondecode(fileread(export_m));
el  = E.elements;
if iscell(el), el_con = cellfun(@(x) x.connector, el, 'UniformOutput', false);
else, el_con = {el.connector}; el = num2cell(el); end
FJ  = jsondecode(fileread(fullfile(rust_cms, 'forces.json')));
fp  = FJ.force_points;
fcon  = string({fp.connector}).';
fgrid = [fp.grid].';  fcomp = [fp.component].';

% Columns to read: every M1 force point
want = startsWith(fcon, "M1_");
Fr = read_f32_cols(fullfile(rust_cms, 'forces.f32'), FJ.columns, [1; find(want) + 1]);
t_r = double(Fr(:, 1));  Fr = Fr(:, 2:end);
wcon = fcon(want);  wgrid = fgrid(want);  wcomp = fcomp(want);

T2 = table();
for s = segs
    for c = conns
        nm = sprintf('M1_%d_%s', s, c);
        r  = ref.(nm);
        nt = min(numel(t_r), numel(r.t));
        % t is float32 in the Rust files: ~4e-6 s resolution at 64 s
        assert(max(abs(t_r(1:nt) - r.t(1:nt))) < 1e-4, '%s: time bases differ.', nm);
        e  = el{strcmp(el_con, nm)};
        i_r = find(wcon == nm);                     % Rust columns, export fpts order
        np  = numel(i_r);
        k_lin = zeros(np, 1);  b_lin = zeros(np, 1);
        if isfield(e.params, 'k_lin'), k_lin = e.params.k_lin(:); end
        if isfield(e.params, 'b_lin'), b_lin = e.params.b_lin(:); end
        assert(numel(k_lin) == np && numel(b_lin) == np, '%s: k_lin/b_lin size.', nm);
        % Reference columns in Rust order
        [tf, j] = ismember([wgrid(i_r), wcomp(i_r)], [r.grid, r.comp], 'rows');
        assert(all(tf), '%s: force point missing in the reference.', nm);
        F_ref = r.force(1:nt, j) + r.disp(1:nt, j).*k_lin.' + r.vel(1:nt, j).*b_lin.';
        F_rs  = double(Fr(1:nt, i_r));
        d     = abs(F_rs - F_ref);
        pk_ref = max(abs(F_ref), [], 1);  pk_rs = max(abs(F_rs), [], 1);
        T2 = [T2; table(string(nm), np, max(pk_ref)/1e3, max(d(:))/1e3, ...
            max(d(:))/max(pk_ref), max(abs(pk_rs - pk_ref)./pk_ref), ...
            'VariableNames', {'connector', 'n', 'peak_F_ref_kN', 'max_diff_kN', ...
            'rel_diff', 'max_rel_peak_diff'})]; %#ok<AGROW>
    end
end
disp(T2)

% Above_M1 group displacements
GJ = jsondecode(fileread(fullfile(rust_cms, 'groups.json')));
gc = GJ.channels;
ig = find(strcmp({gc.group}, 'Above_M1') & strcmp({gc.type}, 'disp'));
G  = read_f32_cols(fullfile(rust_cms, 'groups.f32'), GJ.columns, ig + 1);
S  = load(fullfile(ref_dir, 'groups', 'Above_M1', 'Above_M1_disp.mat'));
f  = S.(char(fieldnames(S)));
crd = string(f.ResponseCoord);
dirs  = ["X+"; "Y+"; "Z+"];
key_r = string([gc(ig).grid].') + dirs([gc(ig).component].');
[tf, j] = ismember(key_r, crd);
assert(all(tf), 'Above_M1: Rust channels missing in the reference.');
nt = min(size(G, 1), size(f.ordinate, 1));
Yr = f.ordinate(1:nt, j);  Ys = double(G(1:nt, :));
fprintf('Above_M1 disp (%d channels): peak ref %.3f mm, max |diff| %.3g mm, rel %.3g\n', ...
    numel(ig), 1e3*max(abs(Yr(:))), 1e3*max(abs(Ys(:) - Yr(:))), max(abs(Ys(:) - Yr(:)))/max(abs(Yr(:))));

%% Test 3: SLE_SP01_RevA1 (Rust) vs reference, M1 displacement histories
% Same earthquake as SLE_CMSshort_1 (input correlation 0.998, zero lag) but
% a different version of the record: RevA1 is upsampled to 1 kHz and band
% limited, the reference record is the 2018 CMS file (lower native rate).
% Test 2 shows the solvers agree, so the differences here measure the
% record version, not the code. Expect agreement, not identity.
fprintf('\n=== Test 3: read_ata_m1disp(SLE_SP01_RevA1) vs reference, full record ===\n');
R3 = read_ata_m1disp(rust_sp, 'segments', segs, 'keep_th', true, 'verbose', false);
T3 = table();
for k = 1:numel(segs)
    s  = segs(k);  g = R3.seg(k).grid;
    Ur = ref_seg_U(ref, s, g, conns);
    nt = min(size(Ur, 1), numel(R3.t));
    rt = ref.(sprintf('M1_%d_GapAxl', s)).t;
    assert(max(abs(R3.t(1:nt) - rt(1:nt))) < 1e-4, 'M1_%d: time bases differ.', s);
    Ur = Ur(1:nt, :, :);  Us = double(R3.seg(k).U(1:nt, :, :));
    Lr = hypot(Ur(:, :, 1), Ur(:, :, 2));  Ls = hypot(Us(:, :, 1), Us(:, :, 2));
    [lr, ir] = max(Lr(:));  [ls, is] = max(Ls(:));
    [~, jr] = ind2sub(size(Lr), ir);  [~, js] = ind2sub(size(Ls), is);
    zr = Ur(:, :, 3);  zs = Us(:, :, 3);
    Dr = Ur - Ur(1, :, :);  E3 = Us - Ur;               % dynamic part, error
    ok = ~isnan(E3);
    T3 = [T3; table(s, 1e3*lr, 1e3*ls, string(g(jr)), string(g(js)), ...
        1e3*max(zr(:)), 1e3*max(zs(:)), 1e3*min(zr(:)), 1e3*min(zs(:)), ...
        1e3*max(abs(E3(ok))), sqrt(mean(E3(ok).^2))/sqrt(mean(Dr(ok).^2)), ...
        'VariableNames', {'seg', 'lat_ref_mm', 'lat_rust_mm', 'lat_node_ref', 'lat_node_rust', ...
        'zmax_ref_mm', 'zmax_rust_mm', 'zmin_ref_mm', 'zmin_rust_mm', ...
        'max_diff_mm', 'nrmse_dyn'})]; %#ok<AGROW>
end
disp(T3)
fprintf('nrmse_dyn = rms(u_rust - u_ref) / rms(u_ref - u_ref(t=0)), over all DOFs and samples\n');

%% Local functions
function U = ref_seg_U(ref, s, g, conns)
% Reference M1 displacements of segment s as [nt x numel(g) x 3], NaN where
% the DOF has no connector; same node order as read_ata_m1disp.
nn = numel(g);
nt = size(ref.(sprintf('M1_%d_GapAxl', s)).disp, 1);
U  = nan(nt, nn, 3);
for c = conns
    r = ref.(sprintf('M1_%d_%s', s, c));
    [tf, row] = ismember(r.grid, g);
    assert(all(tf), 'M1_%d_%s: reference grid not in the node list.', s, c);
    for i = 1:numel(row)
        U(:, row(i), r.comp(i)) = r.disp(:, i);
    end
end
end

function Y = read_f32_cols(fn, nc, cols)
% Columns cols (1-based, t = 1) of a row-major float32 ata-run output.
d = dir(fn);  nt = d.bytes/(4*nc);
fid = fopen(fn, 'r', 'ieee-le');  cl = onCleanup(@() fclose(fid));
Y = zeros(nt, numel(cols), 'single');
nr_chunk = max(1, floor(512*2^20/(4*nc)));  i0 = 0;
while i0 < nt
    nr = min(nr_chunk, nt - i0);
    B  = fread(fid, [nc, nr], '*single');
    Y(i0 + (1:nr), :) = B(cols, :).';
    i0 = i0 + nr;
end
end
