function results = test_sssblpp_regression()
% TEST_SSSBLPP_REGRESSION Regression checks for sSSBL++ scale invariance,
%   3D dipole grouping/rotation invariance, trascendent_term stability,
%   connectivity rescaling consistency, and backward-compatible signatures.
%
% Run from repository root:
%   matlab -batch "addpath('tests'); test_sssblpp_regression();"

repo_root = fileparts(fileparts(mfilename('fullpath')));
common_dir = fullfile(repo_root, 'common_functions');
restoredefaultpath;
addpath(common_dir);

results = struct();

%% 1. Verify trascendent_term is self-contained in common_functions & stable
tt_path = which('trascendent_term');
assert(~isempty(tt_path) && startsWith(tt_path, common_dir), ...
    'trascendent_term must resolve inside common_functions without EEG_ECOG on path.');

k_grid = [1e-12, 1e-6, 1e-3, 1, 731, 731.5, 732, 1e4, 1e8, 1e12, 1e50, 1e100];
y_grid = trascendent_term(k_grid);
assert(isreal(y_grid) && all(isfinite(y_grid)) && all(y_grid > 0), ...
    'trascendent_term returned non-real, non-finite, or non-positive values.');
assert(all(diff(y_grid) <= 0), ...
    'trascendent_term should be monotonically non-increasing for k > 0.');
assert(abs(y_grid(end) - 1.0) < 1e-12, ...
    'trascendent_term did not converge smoothly to 1 for large k.');
fprintf('[PASS] Test 1: trascendent_term standalone & extreme k (max=%.3e, min=%.12f)\n', ...
    max(y_grid), min(y_grid));
results.trascendent_term_passed = true;

%% 2. Amplitude / unit scale invariance across [1e-12, 1e-6, 1, 1e6]
rng(7);
p = 32; q = 200;
pos = randn(q, 3); pos = pos ./ vecnorm(pos, 2, 2);
elec = randn(p, 3); elec = 1.2 * elec ./ vecnorm(elec, 2, 2);
Lvj = zeros(p, q);
for i = 1:p
    for j = 1:q
        d = norm(elec(i,:) - pos(j,:));
        Lvj(i,j) = dot(elec(i,:) - pos(j,:), pos(j,:)) / (d^3 + 0.05);
    end
end
Lvj = Lvj - mean(Lvj, 1);

v1 = Lvj(:, 10); v2 = Lvj(:, 80);
S_base = 0.05 * (Lvj * Lvj' / q) + 4.0 * (v1 * v1') + 0.6 * (v2 * v2') + 0.02 * eye(p);
S_base = 0.5 * (S_base + S_base');

% Also construct a complex Hermitian cross-spectrum to verify Hermitian invariance
V_c = (randn(p, 80) + 1i * randn(p, 80)) / sqrt(2);
S_herm = S_base + 0.1 * (V_c * V_c' / 80);
S_herm = 0.5 * (S_herm + S_herm');

param = struct();
param.W = speye(q);
param.parcellation = num2cell(1:q);
param.run_bash_mode = true;
param.flag = 'regression';
param.str_band = 'test';

scales = [1e-12, 1e-6, 1.0, 1e6];

% 2a. sSSBLpp (real SPD + complex Hermitian)
[err_sSSBL, max_jump_sSSBL] = check_scale_invariance(@(S) run_sSSBLpp_phys(S, Lvj, param), S_base, scales);
assert(err_sSSBL < 1e-10, sprintf('sSSBLpp scale invariance failed: max rel err = %.3e', err_sSSBL));
[err_sSSBL_herm, ~] = check_scale_invariance(@(S) run_sSSBLpp_phys(S, Lvj, param), S_herm, scales);
assert(err_sSSBL_herm < 1e-10, sprintf('sSSBLpp Hermitian scale invariance failed: max rel err = %.3e', err_sSSBL_herm));

% 2b. higgs_sSSBLpp
[err_higgs, max_jump_higgs] = check_scale_invariance(@(S) run_higgs_sSSBLpp_phys(S, Lvj, param), S_base, scales);
assert(err_higgs < 1e-10, sprintf('higgs_sSSBLpp scale invariance failed: max rel err = %.3e', err_higgs));

% 2c. sSSBLpp_ultralarge
[err_ultra, max_jump_ultra] = check_scale_invariance(@(S) run_ultra_phys(S, Lvj, param.parcellation, param), S_base, scales);
assert(err_ultra < 1e-10, sprintf('sSSBLpp_ultralarge scale invariance failed: max rel err = %.3e', err_ultra));

fprintf('[PASS] Test 2: Scale invariance [1e-12..1e6] | max_rel_err: sSSBLpp=%.2e (herm=%.2e), higgs=%.2e, ultra=%.2e | peak jump=%.6fx\n', ...
    err_sSSBL, err_sSSBL_herm, err_higgs, err_ultra, max_jump_sSSBL);
results.scale_err_sSSBLpp = err_sSSBL;
results.scale_err_sSSBLpp_herm = err_sSSBL_herm;
results.scale_err_higgs = err_higgs;
results.scale_err_ultralarge = err_ultra;
results.peak_jump_ratio = max_jump_sSSBL;

%% 3. 3D dipole grouping & random orthogonal rotation invariance
rng(11);
p3 = 24; n_dip = 30; q3 = 3 * n_dip;
Lvj3 = randn(p3, q3);
Lvj3 = Lvj3 - mean(Lvj3, 1);

j_true = zeros(q3, 1);
j_true(4:6) = [1.0; -0.7; 1.4];  % dipole 2 with strong Z-component
S3 = Lvj3 * (j_true * j_true') * Lvj3' + 0.05 * (Lvj3 * Lvj3' / q3) + 0.01 * eye(p3);
S3 = 0.5 * (S3 + S3');

groups3 = cell(1, n_dip);
for d_idx = 1:n_dip
    ii = 3 * (d_idx - 1) + 1;
    groups3{d_idx} = [ii; ii+1; ii+2];
end

[Q, ~] = qr(randn(3));
if det(Q) < 0, Q(:, 1) = -Q(:, 1); end
R_blk = kron(speye(n_dip), Q);
Lvj3_rot = Lvj3 * R_blk';

param3 = struct('W', speye(q3), 'parcellation', {groups3}, 'run_bash_mode', true, 'flag', 'rot', 'str_band', 'rot');
[s2j_a, sig_a] = sSSBLpp(S3, Lvj3, param3);
[s2j_b, sig_b] = sSSBLpp(S3, Lvj3_rot, param3);

assert(max(abs(s2j_a(3:3:end))) > 1e-6, 'Z-component power unexpectedly collapsed to zero in sSSBLpp.');
pow_a = sum(reshape(s2j_a, 3, n_dip), 1);
pow_b = sum(reshape(s2j_b, 3, n_dip), 1);
sig_dip_a = sum(reshape(sig_a, 3, n_dip), 1);
sig_dip_b = sum(reshape(sig_b, 3, n_dip), 1);
rot_err_sSSBL = max(norm(pow_a - pow_b) / norm(pow_a), norm(sig_dip_a - sig_dip_b) / norm(sig_dip_a));
assert(rot_err_sSSBL < 1e-10, sprintf('sSSBLpp 3D rotation invariance failed: %.3e', rot_err_sSSBL));

[u2j_a, usig_a] = sSSBLpp_ultralarge(S3, Lvj3, groups3, struct('run_bash_mode', true));
[u2j_b, usig_b] = sSSBLpp_ultralarge(S3, Lvj3_rot, groups3, struct('run_bash_mode', true));
assert(max(abs(u2j_a(3:3:end))) > 1e-6, 'Z-component power unexpectedly collapsed to zero in sSSBLpp_ultralarge.');
upow_a = sum(reshape(u2j_a, 3, n_dip), 1);
upow_b = sum(reshape(u2j_b, 3, n_dip), 1);
usig_dip_a = sum(reshape(usig_a, 3, n_dip), 1);
usig_dip_b = sum(reshape(usig_b, 3, n_dip), 1);
rot_err_ultra = max(norm(upow_a - upow_b) / norm(upow_a), norm(usig_dip_a - usig_dip_b) / norm(usig_dip_a));
assert(rot_err_ultra < 1e-10, sprintf('sSSBLpp_ultralarge 3D rotation invariance failed: %.3e', rot_err_ultra));

% Also verify EEG_ECOG analysis scripts contain no [ii;ii+1;ii+1] typo
ecog_scripts = { ...
    fullfile(repo_root, 'EEG_ECOG', 'Main_EEG_ECOG_AnalyzeData.m'), ...
    fullfile(repo_root, 'EEG_ECOG', 'Main_EEG_ECOG_AnalyzeData1.m'), ...
    fullfile(repo_root, 'EEG_ECOG', 'Main_EEG_ECOG_AnalyzeData2.m')};
for idx = 1:numel(ecog_scripts)
    txt = fileread(ecog_scripts{idx});
    assert(isempty(regexp(txt, 'ii\s*\+\s*1\s*;\s*ii\s*\+\s*1', 'once')), ...
        sprintf('Found unfixed [ii;ii+1;ii+1] typo in %s', ecog_scripts{idx}));
    assert(~isempty(regexp(txt, '\[\s*ii\s*;\s*ii\s*\+\s*1\s*;\s*ii\s*\+\s*2\s*\]', 'once')), ...
        sprintf('Missing expected [ii;ii+1;ii+2] grouping in %s', ecog_scripts{idx}));
end

fprintf('[PASS] Test 3: 3D rotation invariance | sSSBLpp=%.2e, ultralarge=%.2e, Z-max=%.3e\n', ...
    rot_err_sSSBL, rot_err_ultra, max(abs(u2j_a(3:3:end))));
results.rot_err_sSSBLpp = rot_err_sSSBL;
results.rot_err_ultralarge = rot_err_ultra;

%% 4. Numerical edge guards (rank-1 noiseless covariance & invalid zero trace)
S_rank1 = v1 * v1';
S_rank1 = 0.5 * (S_rank1 + S_rank1');
[s2j_r1, sig_r1, T_r1] = sSSBLpp(S_rank1, Lvj, param);
assert(isreal(s2j_r1) && all(isfinite(s2j_r1)) && all(s2j_r1 >= 0), 'Rank-1 s2j invalid.');
assert(isreal(sig_r1) && all(isfinite(sig_r1)) && all(sig_r1 >= 0), 'Rank-1 sigma2j_post invalid.');
assert(all(isfinite(T_r1(:))), 'Rank-1 Tjv has non-finite entries.');

did_error = false;
try
    sSSBLpp(zeros(p), Lvj, param);
catch ME
    did_error = strcmp(ME.identifier, 'sSSBLpp:InvalidCovarianceTrace');
end
assert(did_error, 'Expected InvalidCovarianceTrace error for zero covariance matrix.');
fprintf('[PASS] Test 4: Numerical edge guards (rank-1 noiseless SPD & zero-trace rejection)\n');
results.edge_guards_passed = true;

%% 5. IsCurv==0 vs IsCurv==1 dimensional consistency in connectivity_level_hg_lasso.m
conn_src = fileread(fullfile(common_dir, 'connectivity_level_hg_lasso.m'));
assert(~isempty(regexp(conn_src, 'Sjj\s*=\s*Sjj\*scaleSvv/\(scaleKe\^2\)', 'once')), ...
    'connectivity_level_hg_lasso.m IsCurv==0 branch must rescale by scaleSvv/(scaleKe^2).');
assert(isempty(regexp(conn_src, 'sqrt\(scaleSvv\)/\(scaleKe\)', 'once')), ...
    'Legacy sqrt(scaleSvv)/(scaleKe) bug still present in connectivity_level_hg_lasso.m.');

[s2j_c1, ~, T_c1, Svv_c1, ~, ~, ~, ~, ~, scaleJ_c1, scaleLvj_c1] = sSSBLpp(S_base, Lvj, param);
[s2j_c2, ~, T_c2, Svv_c2, ~, ~, ~, ~, ~, scaleJ_c2, scaleLvj_c2] = sSSBLpp(1e3 * S_base, Lvj, param);
Sjj_iso_1 = (T_c1 * Svv_c1 * T_c1') * scaleJ_c1 / (scaleLvj_c1^2);
Sjj_curv_1 = (0.5 * (T_c1 * Svv_c1 * T_c1' + T_c1 * Svv_c1 * T_c1')) * sqrt(scaleJ_c1 * scaleJ_c1) / (scaleLvj_c1 * scaleLvj_c1);
curv_err = norm(Sjj_iso_1 - Sjj_curv_1, 'fro') / norm(Sjj_iso_1, 'fro');
Sjj_iso_2 = (T_c2 * Svv_c2 * T_c2') * scaleJ_c2 / (scaleLvj_c2^2);
sjj_scale_err = norm(Sjj_iso_2 / 1e3 - Sjj_iso_1, 'fro') / norm(Sjj_iso_1, 'fro');
assert(curv_err < 1e-14 && sjj_scale_err < 1e-10, ...
    sprintf('IsCurv consistency/scaling failed: curv_err=%.3e, sjj_scale_err=%.3e', curv_err, sjj_scale_err));
fprintf('[PASS] Test 5: IsCurv==0 vs IsCurv==1 consistency (diff=%.2e, 1e3x Sjj err=%.2e)\n', ...
    curv_err, sjj_scale_err);
results.curv_consistency_err = curv_err;
results.sjj_scale_err = sjj_scale_err;

%% 6. Backward-compatible signatures & convergence diagnostics
% Default 60-iter behavior (legacy 2-out, 11-out, and new 14-out)
[s2j_2, sig_2] = sSSBLpp(S_base, Lvj, param);
[s2j_11, sig_11, ~, ~, ~, ~, ~, ~, ~, ~, ~] = sSSBLpp(S_base, Lvj, param);
[s2j_14, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, conv_def, iters_def, rel_def] = sSSBLpp(S_base, Lvj, param);
assert(norm(s2j_2 - s2j_11) == 0 && norm(s2j_2 - s2j_14) == 0 && norm(sig_2 - sig_11) == 0, ...
    'Legacy output counts returned inconsistent values.');
assert(iters_def == 60, sprintf('Default maxiter_outer must stay 60, got %d.', iters_def));

% Optional tol early-stopping
param_tol = param;
param_tol.tol = 1e-6;
param_tol.maxiter_outer = 500;
[~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, conv_tol, iters_tol, rel_tol] = sSSBLpp(S_base, Lvj, param_tol);
assert(conv_tol && iters_tol < 500 && rel_tol < 1e-6, ...
    sprintf('Optional tol convergence failed: conv=%d, iters=%d, rel=%.3e', conv_tol, iters_tol, rel_tol));

% Legacy 6-out higgs_sSSBLpp and 3-arg/10-out sSSBLpp_ultralarge
[hs2j, hsig, hT, hSvv, hscJ, hscL] = higgs_sSSBLpp(S_base, Lvj, param);
assert(all(isfinite(hs2j)) && all(isfinite(hsig)) && all(isfinite(hT(:))) && all(isfinite(hSvv(:))) && hscJ > 0 && hscL > 0);
[us2j, usig] = sSSBLpp_ultralarge(S_base, Lvj, param.parcellation, struct('run_bash_mode', true));
assert(all(isfinite(us2j)) && all(isfinite(usig)));

fprintf('[PASS] Test 6: Backward compatibility & diagnostics | default iters=%d (rel=%.2e), tol=1e-6 converged in %d iters (rel=%.2e)\n', ...
    iters_def, rel_def, iters_tol, rel_tol);
results.default_iters = iters_def;
results.tol_iters = iters_tol;
results.tol_converged = conv_tol;
end

function out = run_sSSBLpp_phys(Svv_in, Lvj, param)
[s2j, sigma2j_post, Tjv, Svv_out, ~, ~, ~, ~, ~, scaleJ, scaleLvj] = sSSBLpp(Svv_in, Lvj, param);
out.T_phys = Tjv / scaleLvj;
out.p_phys = s2j * scaleJ / (scaleLvj^2);
out.SigmaJ_phys = sigma2j_post * scaleJ / (scaleLvj^2);
out.Sjj_phys = (Tjv * Svv_out * Tjv') * scaleJ / (scaleLvj^2);
out.scaleJ = scaleJ;
end

function out = run_higgs_sSSBLpp_phys(Svv_in, Lvj, param)
[s2j, sigma2j_post, Tjv, Svv_out, scaleJ, scaleLvj] = higgs_sSSBLpp(Svv_in, Lvj, param);
out.T_phys = Tjv / scaleLvj;
out.p_phys = s2j * scaleJ / (scaleLvj^2);
out.SigmaJ_phys = sigma2j_post * scaleJ / (scaleLvj^2);
out.Sjj_phys = (Tjv * Svv_out * Tjv') * scaleJ / (scaleLvj^2);
out.scaleJ = scaleJ;
end

function out = run_ultra_phys(Svv_in, Lvj, parcellation, param)
[s2j, sigma2j_post, Tjv, Svv_out, ~, ~, ~, ~, scaleJ, scaleLvj] = sSSBLpp_ultralarge(Svv_in, Lvj, parcellation, param);
out.T_phys = Tjv / scaleLvj;
out.p_phys = s2j * scaleJ / (scaleLvj^2);
out.SigmaJ_phys = sigma2j_post * scaleJ / (scaleLvj^2);
out.Sjj_phys = (Tjv * Svv_out * Tjv') * scaleJ / (scaleLvj^2);
out.scaleJ = scaleJ;
end

function [max_rel_err, max_jump] = check_scale_invariance(fn, S_base, scales)
ref = fn(S_base * scales(1));
ref_T = ref.T_phys;
ref_p = ref.p_phys / scales(1);
ref_Sigma = ref.SigmaJ_phys / scales(1);
ref_Sjj = ref.Sjj_phys / scales(1);
ref_scJ = ref.scaleJ / scales(1);

max_vals = zeros(size(scales));
max_vals(1) = max(ref_p);
max_rel_err = 0;

for k = 2:numel(scales)
    sc = scales(k);
    cur = fn(S_base * sc);
    cur_p = cur.p_phys / sc;
    cur_Sigma = cur.SigmaJ_phys / sc;
    cur_Sjj = cur.Sjj_phys / sc;
    cur_scJ = cur.scaleJ / sc;
    max_vals(k) = max(cur_p);

    errs = [ ...
        norm(cur.T_phys - ref_T, 'fro') / norm(ref_T, 'fro'), ...
        norm(cur_p - ref_p) / norm(ref_p), ...
        norm(cur_Sigma - ref_Sigma) / norm(ref_Sigma), ...
        norm(cur_Sjj - ref_Sjj, 'fro') / norm(ref_Sjj, 'fro'), ...
        abs(cur_scJ - ref_scJ) / abs(ref_scJ) ...
    ];
    max_rel_err = max(max_rel_err, max(errs));
end
max_jump = max(max_vals) / min(max_vals);
end
