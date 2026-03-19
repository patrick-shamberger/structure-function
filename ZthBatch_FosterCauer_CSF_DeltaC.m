function ZthBatch_FosterCauer_CSF_DeltaC()
% ZthBatch_FosterCauer_CSF_DeltaC
%
% Open source style MATLAB workflow for extracting thermal impedance models
% (Foster and Cauer RC networks) from measured Zth(t) data, then generating:
%   - Zth overlays
%   - Foster fits and Cauer fits
%   - Signed percent error
%   - Time constant spectra (discrete sticks, density per decade, cumulative)
%   - Cumulative structure function (CSF): ΣC versus ΣR
%   - Optional reference minus case structure function differences:
%       ΔΣC(ΣR) and incremental ΔC over ΣR segments (overlap safe)
%   - Text exports per file:
%       1) time vs predicted Zth from the extracted Cauer ladder
%       2) extracted Cauer ladder RC (series R in col 1, shunt C in col 2)
%
%
% Input file format (for each selected file):
%   Two numeric columns:
%     col 1: time, t [s]
%     col 2: one of:
%       - Zth(t) [K/W]
%       - DeltaT(t) [K] or [C] (converted to Zth = DeltaT / Power)
%       - Temperature T(t) [K] or [C] (converted to DeltaT = T - T(1), then Zth)
%
% Sign convention and curve direction:
%   This workflow assumes the input data represent a step-like *increasing*
%   thermal impedance Zth(t) versus time (typical for a heating step response).
%
%   IMPORTANT: Choose "Heating" or "Cooling" in the popup based ONLY on the
%   direction of the Zth(t) curve with time:
%
%     - Select "Heating"  if Zth(t) INCREASES with time (step-up behavior).
%     - Select "Cooling"  if Zth(t) DECREASES with time (decay behavior).
%
%   Some users label datasets as "cooling" even after converting them into a
%   step-like increasing impedance (e.g., Z_step = Z(t0) - Z(t)), which can
%   make Zth(t) increase with time. In that case, you must still select
%   "Heating" because the curve is increasing.
%
%   When "Cooling" is selected, the code converts a decreasing curve into a
%   step-like increasing form required by the NNLS kernel:
%       Z_step(t) = Z(t0) - Z(t)
%   then clamps negative values to zero for numerical stability:
%       Z_step(t) = max(Z_step(t), 0)

% Core model equations used here:
%
%   1) Foster transfer function (thermal impedance in Laplace domain)
%      Z_F(s) = Σ_i  R_i / (1 + s τ_i),  where τ_i = R_i C_i
%
%   2) Foster step response (temperature rise per unit step power)
%      Z_F(t) = Σ_i  R_i (1 - exp(-t/τ_i))
%
%   3) NNLS identification on a fixed log spaced τ grid
%      Given measured Z(t_k), solve for nonnegative R:
%        minimize_R   || H R - Z ||_2^2
%        subject to   R_i >= 0
%      with kernel:
%        H(k,i) = 1 - exp(-t_k / τ_i)
%
%      Then compute Foster capacitances:
%        C_i = τ_i / R_i  (for R_i > 0)
%
%   4) Foster to Cauer conversion (Cauer II ladder synthesis)
%      We form the rational impedance Z(s) from Foster terms, then perform a
%      continued fraction style extraction to obtain a ladder:
%        series R_1, shunt C_1, series R_2, shunt C_2, ...
%      with positivity floors to enforce passivity.
%
%   5) Cumulative structure function (CSF) from Cauer ladder
%      ΣR_n = Σ_{k=1..n} R_series(k)
%      ΣC_n = Σ_{k=1..n} C_shunt(k)
%
% Outputs:
%   A folder named "ZthBatchOutputs" is created inside the reference directory.
%   Figures are exported as PNGs (see export section). Text exports for each
%   input file are written next to the reference file (refPath).
%
% Notes:
%   - The plotting ranges are chosen for your typical datasets and can be edited.
%   - The "Reference minus case" part is skipped automatically in single file mode.
%

% -------------------------------------------------------------------------

clc; close all;

%% ---------------- User parameters (edit as needed) ----------------
P = default_params();

%% ---------------- Run mode: single file vs reference + cases ----------------
runMode = questdlg( ...
    'Run mode?', ...
    'ZthBatch mode', ...
    'Single file (no case)', 'Reference + cases', 'Single file (no case)');

if isempty(runMode)
    disp('Cancelled.');
    return;
end

% IMPORTANT: match the questdlg option text exactly
isSingle = strcmpi(runMode, 'Single file (no case)');

%% ---------------- Heating vs cooling ----------------
modeChoice = questdlg( ...
    'Are these HEATING (step up) or COOLING (decay) curves?', ...
    'Curve type', ...
    'Heating', 'Cooling', 'Heating');

if isempty(modeChoice)
    disp('Cancelled.');
    return
end

isCooling = strcmpi(modeChoice, 'Cooling');

%% ---------------- Column 2 meaning ----------------
col2Mode = questdlg( ...
    'How should the 2nd column be interpreted?', ...
    'Column 2 meaning', ...
    'Zth (K/W)', 'DeltaT (C or K)', 'Temperature T (C or K)', 'Zth (K/W)');

if isempty(col2Mode)
    disp('Cancelled.');
    return
end

% Power needed to convert DeltaT or Temperature to Zth
% Zth(t) = DeltaT(t) / Power_W
Power_W = 1;
if ~strcmpi(col2Mode, 'Zth (K/W)')
    ansP = inputdlg({'Enter Power in W to convert Zth = DeltaT / P:'}, ...
        'Power for DeltaT conversion', 1, {'1'});
    if isempty(ansP)
        disp('Cancelled.');
        return
    end
    Power_W = str2double(ansP{1});
    if ~isfinite(Power_W) || Power_W <= 0
        error('Power must be a finite positive number.');
    end
end

%% ---------------- File selection ----------------
if isSingle
    % Single file mode: treat the one selected file as "reference"
    [refFile, refPath] = uigetfile(P.fileFilter, 'Select file (2 columns: t, col2)');
    if isequal(refFile,0), disp('Cancelled.'); return; end
    refFull = fullfile(refPath, refFile);

    caseFull = {};          % none
    names   = {refFile};    % only one
    nAll    = 1;
    idxRef  = 1;

else
    % Reference plus cases mode
    [refFile, refPath] = uigetfile(P.fileFilter, 'Select REFERENCE file (2 columns: t, col2)');
    if isequal(refFile,0), disp('Cancelled.'); return; end
    refFull = fullfile(refPath, refFile);

    [caseFiles, casePath] = uigetfile(P.fileFilter, ...
        'Select CASE file(s) (MultiSelect)', 'MultiSelect', 'on');
    if isequal(caseFiles,0), disp('Cancelled.'); return; end
    if ischar(caseFiles), caseFiles = {caseFiles}; end

    caseFull = cellfun(@(f) fullfile(casePath, f), caseFiles, 'UniformOutput', false);

    names  = [{refFile}; caseFiles(:)];
    nAll   = numel(names);
    idxRef = 1;
end

% Default colormap for multi curve plotting
colors = lines(max(nAll, 7));

%% ---------------- Load and extract for reference ----------------
% Load two columns (robust parsing)
rawRef = load_two_col(refFull);

% Interpret column 2 as Zth (or convert from DeltaT or T)
[tRef, zRef] = interpret_col2(rawRef(:,1), rawRef(:,2), col2Mode, Power_W);

% Clean, sort, unique times
[tRef, zRef] = preprocess_xy(tRef, zRef);

% Cooling conversion: convert decay into step like rise
% For cooling, Z(t) typically decreases. To use the step response kernel, use:
%   zStep(t) = z(t0) - z(t)  and clamp to nonnegative.
if isCooling
    zRef = zRef(1) - zRef;
end
zRef = max(zRef, 0);

Res = repmat(empty_result_struct(), nAll, 1);

% Extract Foster and Cauer models for reference
Res(idxRef) = extract_one(tRef, zRef, names{idxRef}, P);

% Export per file text outputs next to the reference file
export_cauer_outputs(refPath, names{idxRef}, ...
    Res(idxRef).t, Res(idxRef).Z_cauer, ...
    Res(idxRef).R_series, Res(idxRef).C_shunt);

%% ---------------- Load and extract for cases ----------------
for i = 2:nAll
    raw = load_two_col(caseFull{i-1});
    [t, z] = interpret_col2(raw(:,1), raw(:,2), col2Mode, Power_W);
    [t, z] = preprocess_xy(t, z);

    if isCooling
        z = z(1) - z;
    end
    z = max(z, 0);

    Res(i) = extract_one(t, z, names{i}, P);

    export_cauer_outputs(refPath, names{i}, ...
        Res(i).t, Res(i).Z_cauer, ...
        Res(i).R_series, Res(i).C_shunt);
end

%% ---------------- Save MATLAB outputs ----------------
outDir = fullfile(refPath, 'ZthBatchOutputs');
if ~exist(outDir, 'dir'), mkdir(outDir); end
save(fullfile(outDir, 'ZthBatch_Results.mat'), 'Res', 'P', 'col2Mode', 'Power_W');

fprintf('Saved MAT results:\n  %s\n', fullfile(outDir, 'ZthBatch_Results.mat'));

%% =====================================================================
% FIG 1: Zth(t) overlays (measured)
% ---------------------------------------------------------------------
% Plots measured Zth(t) on log log axes.
%% =====================================================================
figure(1); clf;
set(gcf,'Units','inches','Position',[1.5 1.5 6.0 4.2]);
ax = gca; hold(ax,'on'); box(ax,'on'); grid(ax,'off');

h = gobjects(0); leg = {};
for i = 1:nAll
    if isempty(Res(i).t), continue; end
    lw = 1.2; if i==idxRef, lw = 2.0; end
    h(end+1) = loglog(ax, Res(i).t, max(Res(i).Z, eps), '-', ...
        'Color', colors(i,:), 'LineWidth', lw); %#ok<AGROW>
    leg{end+1} = names{i}; %#ok<AGROW>
end
legend(ax, h, leg, 'Interpreter','none', 'Location','bestoutside');
xlabel('t (s)','Interpreter','tex');
ylabel('Z_{th}(t) (K/W)','Interpreter','tex');
title('Measured Z_{th}(t) overlays (reference thicker)','Interpreter','tex');
set(ax,'XScale','log','YScale','log');

%% =====================================================================
% FIG 2: Zth fits (Data vs Foster vs Cauer), tiled
% ---------------------------------------------------------------------
% Shows the quality of the fitted networks per file:
%   Data: measured Zth(t)
%   Foster: H(t,τ)*R solution from NNLS
%   Cauer: ladder simulated step response
%% =====================================================================
figure(2); clf;
set(gcf,'Units','inches','Position',[1.5 1.5 10.5 6.5]);
nTile = min(nAll, P.maxSubplots);
tlo = tiledlayout(ceil(nTile/2), 2, 'TileSpacing','compact','Padding','compact');

for i = 1:nTile
    nexttile; hold on; box on; grid off;
    if isempty(Res(i).t)
        title(sprintf('%s (skipped)', names{i}), 'Interpreter','none');
        continue
    end

    loglog(Res(i).t, max(Res(i).Z, eps), 'k-', 'LineWidth', 1.4, 'DisplayName','Data');
    loglog(Res(i).t, max(Res(i).Z_foster, eps), '--', 'LineWidth', 1.1, 'DisplayName','Foster');
    loglog(Res(i).t, max(Res(i).Z_cauer, eps), ':', 'LineWidth', 1.6, 'DisplayName','Cauer');

    xlabel('t (s)'); ylabel('Z_{th} (K/W)');
    title(sprintf('%s | RMSE_F=%.2e, RMSE_C=%.2e', names{i}, Res(i).rmseF, Res(i).rmseC), ...
        'Interpreter','none');
    legend('Location','best');
    set(gca,'XScale','log','YScale','log');
end
title(tlo, 'Z_{th}(t) fits per file (first N shown)', 'Interpreter','tex');

%% =====================================================================
% FIG 3: Signed percent error overlays (Cauer vs measured)
% ---------------------------------------------------------------------
% Percent error definition used:
%   peC(t) = 100 * (Z_cauer(t) - Z_meas(t)) / max(|Z_meas(t)|, z_den_floor)
%% =====================================================================
figure(3); clf;
set(gcf,'Units','inches','Position',[1.5 1.5 6.0 4.2]);
ax = gca; hold(ax,'on'); box(ax,'on'); grid(ax,'off');
yline(0,'k-','HandleVisibility','off');

for i = 1:nAll
    if isempty(Res(i).t) || isempty(Res(i).peC), continue; end
    lw = 1.1; if i==idxRef, lw = 1.8; end
    semilogx(ax, Res(i).t, Res(i).peC, '-', 'Color', colors(i,:), 'LineWidth', lw);
end
xlabel('t (s)','Interpreter','tex');
ylabel('Percent error (%)','Interpreter','tex');
title('Signed percent error: 100 (Z_{cauer}-Z_{meas})/Z_{meas}','Interpreter','tex');
legend(ax, names, 'Interpreter','none', 'Location','bestoutside');
ylim(ax, [-50 50]);
set(ax,'XScale','log');
%% =====================================================================
% FIG 4 to 6: Time constant spectra overlays
% ---------------------------------------------------------------------
% Definitions:
%   Discrete Foster residues: {τ_i, R_i}
%   "Stick spectrum": plot R_i at each τ_i
%   "Density per decade": dR/dlog10(τ) ≈ R_i / Δlog10(τ)_i
%   "Cumulative": R_cum(τ) = Σ_{τ_j <= τ} R_j
%% =====================================================================

% (A) Discrete sticks: R_i(τ_i)
figure(4); clf;
set(gcf,'Units','inches','Position',[1.5 1.5 6.2 4.2]);
ax = gca; hold(ax,'on'); box(ax,'on'); grid(ax,'off');
set(ax,'XScale','log');

for i = 1:nAll
    Sx = Res(i).TCS;
    if isempty(Sx.tau), continue; end
    m = isfinite(Sx.tau) & isfinite(Sx.Ri) & (Sx.tau > 0) & (Sx.Ri > 0);
    if nnz(m) < 1, continue; end

    tau = Sx.tau(m); Ri = Sx.Ri(m);
    x = [tau(:)'; tau(:)'; nan(1,numel(tau))];
    y = [zeros(1,numel(tau)); Ri(:)'; nan(1,numel(tau))];
    semilogx(ax, x(:), y(:), '-', 'Color', colors(i,:), 'LineWidth', 1.0);
end
xlabel('\tau (s)','Interpreter','tex');
ylabel('R_i (K/W)','Interpreter','tex');
title('Discrete time constant spectrum: R_i(\tau_i) (sticks)','Interpreter','tex');
legend(ax, names, 'Interpreter','none', 'Location','bestoutside');
xlim(ax, [1e-4 1e4]);

% (B) Density per decade: dR/dlog10(τ) displayed as piecewise constant bins
figure(5); clf;
set(gcf,'Units','inches','Position',[1.5 1.5 6.2 4.2]);
ax = gca; hold(ax,'on'); box(ax,'on'); grid(ax,'off');
set(ax,'XScale','log');

for i = 1:nAll
    Sx = Res(i).TCS;
    if isempty(Sx.tau) || isempty(Sx.dR_dlog10tau), continue; end

    m = isfinite(Sx.tau) & isfinite(Sx.dR_dlog10tau) & (Sx.tau > 0) & (Sx.dR_dlog10tau > 0);
    if nnz(m) < 2, continue; end

    tau = Sx.tau(m);
    y   = Sx.dR_dlog10tau(m);
    [tau, ord] = sort(tau(:), 'ascend');
    y = y(ord);

    % Recompute log bin edges (same construction as time_constant_spectrum_from_foster)
    log10tau = log10(tau);
    mid = 0.5*(log10tau(1:end-1) + log10tau(2:end));

    edges = zeros(numel(tau)+1,1);
    edges(2:end-1) = mid;
    edges(1)   = log10tau(1) - (mid(1) - log10tau(1));
    edges(end) = log10tau(end) + (log10tau(end) - mid(end));

    tau_edges = 10.^edges;

    % "post" convention: y(k) applies on [tau_edges(k), tau_edges(k+1))
    stairs(ax, tau_edges, [y; y(end)], '-', 'Color', colors(i,:), 'LineWidth', 1.1);
end

xlabel('\tau (s)','Interpreter','tex');
ylabel('dR/dlog_{10}(\tau) (K/W per decade)','Interpreter','tex');
title('Spectrum density per decade overlays','Interpreter','tex');
legend(ax, names, 'Interpreter','none', 'Location','bestoutside');
xlim(ax, [1e-4 1e4]);

% (C) Cumulative spectrum: R_cum(τ)
figure(6); clf;
set(gcf,'Units','inches','Position',[1.5 1.5 6.2 4.2]);
ax = gca; hold(ax,'on'); box(ax,'on'); grid(ax,'off');
set(ax,'XScale','log');

for i = 1:nAll
    Sx = Res(i).TCS;
    if isempty(Sx.tau), continue; end
    m = isfinite(Sx.tau) & isfinite(Sx.Rcum) & (Sx.tau > 0);
    if nnz(m) < 2, continue; end
    semilogx(ax, Sx.tau(m), Sx.Rcum(m), '-', 'Color', colors(i,:), 'LineWidth', 1.1);
end
xlabel('\tau (s)','Interpreter','tex');
ylabel('R_{cum}(\tau) (K/W)','Interpreter','tex');
title('Integrated spectrum: cumulative resistance overlays','Interpreter','tex');
legend(ax, names, 'Interpreter','none', 'Location','bestoutside');
xlim(ax, [1e-4 1e4]);

maxRcum = 0;
for i = 1:nAll
    if ~isempty(Res(i).TCS) && ~isempty(Res(i).TCS.Rcum)
        maxRcum = max(maxRcum, max(Res(i).TCS.Rcum(isfinite(Res(i).TCS.Rcum))));
    end
end
ylim(ax, [0 maxRcum]);

%% =====================================================================
% FIG 7: CSF overlays (ΣC vs ΣR)
% ---------------------------------------------------------------------
% Built from the extracted Cauer ladder:
%   R_cum = cumsum(R_series)
%   C_cum = cumsum(C_shunt)
% Display uses a right continuous stair representation (up then over).
%% =====================================================================
figure(7); clf;
set(gcf,'Units','inches','Position',[1.5 1.5 6.0 4.2]);
ax = gca; hold(ax,'on'); box(ax,'on'); grid(ax,'off');
set(ax,'YScale','log');

for i = 1:nAll
    if isempty(Res(i).R_cum) || isempty(Res(i).C_cum), continue; end
    [xs, ys] = csf_stair_xy(Res(i).R_cum, Res(i).C_cum, true);
    ys = max(ys, eps);
    lw = 1.1; if i==idxRef, lw = 2.0; end
    plot(ax, xs, ys, '-', 'Color', colors(i,:), 'LineWidth', lw);
end
xlabel('\Sigma R_{\theta} (K/W)','Interpreter','tex');
ylabel('\Sigma C_{\theta} (J/K)','Interpreter','tex');
title('CSF overlays (stair, up then over); reference thicker','Interpreter','tex');
legend(ax, names, 'Interpreter','none', 'Location','bestoutside');

Rmax = 0;
for i = 1:nAll
    if ~isempty(Res(i).R_cum)
        Rmax = max(Rmax, max(Res(i).R_cum(isfinite(Res(i).R_cum))));
    end
end
xlim(ax, [0 Rmax]);
ylim(ax, [1e-4 1e7]);

%% If single file mode, skip subtraction plots and export figures now
if nAll <= 1
    exportgraphics(figure(1),  fullfile(outDir,'Fig1_Zth_overlays.png'), 'Resolution', 300);
    exportgraphics(figure(3),  fullfile(outDir,'Fig3_PE_overlays.png'),  'Resolution', 300);
    exportgraphics(figure(4),  fullfile(outDir,'Fig4_TCS_Ri_sticks.png'),'Resolution', 300);
    exportgraphics(figure(5),  fullfile(outDir,'Fig5_TCS_dR.png'),       'Resolution', 300);
    exportgraphics(figure(6),  fullfile(outDir,'Fig6_TCS_Rcum.png'),     'Resolution', 300);
    exportgraphics(figure(7),  fullfile(outDir,'Fig7_CSF_overlays.png'), 'Resolution', 300);
    fprintf('Exported PNG figures (single file mode) to:\n  %s\n', outDir);
    return
end

%% =====================================================================
% Reference minus case analysis (overlap safe mapping)
% ---------------------------------------------------------------------
% We compute differences in cumulative capacitance along cumulative resistance:
%   ΔΣC(ΣR) = ΣC_case(ΣR) - ΣC_ref(ΣR)
% evaluated on a global union knot axis in ΣR and using right continuous
% interpolation to avoid nonphysical smoothing.
%
% Then incremental ΔC over each segment is:
%   ΔC_seg(k) = ΔΣC(R_{k+1}) - ΔΣC(R_k)
%% =====================================================================

refRs = Res(idxRef).R_series(:);
refCs = Res(idxRef).C_shunt(:);
assert(~isempty(refRs) && ~isempty(refCs), 'Reference ladder missing.');

Rk_ref = [0; cumsum(refRs)];
Ck_ref = [0; cumsum(refCs)];
Rend_ref = Rk_ref(end);

if ~isfinite(Rend_ref) || Rend_ref <= 0
    warning('Reference ladder has invalid cumulative resistance (Rend_ref=%g). Skipping DeltaC plots.', Rend_ref);
    return
end

Rcollect = Rk_ref(:);
Rstop_each = nan(nAll,1);
Rstop_each(idxRef) = Rend_ref;

for i = 2:nAll
    Rs = Res(i).R_series(:);
    Cs = Res(i).C_shunt(:);
    if isempty(Rs) || isempty(Cs), continue; end
    Rk = [0; cumsum(Rs)];
    Rcollect = [Rcollect; Rk(Rk <= Rend_ref)]; %#ok<AGROW>
    Rstop_each(i) = min(Rend_ref, Rk(end));
end

Raxis = unique_tol([0; Rcollect; Rend_ref], P.tolKnot);
Raxis = Raxis(Raxis >= 0 & Raxis <= Rend_ref);
Raxis = sort(Raxis(:));
if isempty(Raxis)
    warning('Raxis became empty. Forcing [0, Rend_ref].');
    Raxis = [0; Rend_ref];
end
if abs(Raxis(1)) > P.tolKnot, Raxis = [0; Raxis]; end
if abs(Raxis(end) - Rend_ref) > P.tolKnot, Raxis(end+1,1) = Rend_ref; end

Ccum_ref_axis = interp1(Rk_ref, Ck_ref, Raxis, 'previous', NaN);
assert(all(isfinite(Ccum_ref_axis)), 'Ref cumulative C had NaNs on its own axis.');

caseIdx = (2:nAll).';
nCase = numel(caseIdx);
nKnot = numel(Raxis);
nSeg  = nKnot - 1;

dSigC_mat = nan(nCase, nKnot);
dCseg_mat = nan(nCase, nSeg);

for ii = 1:nCase
    i = caseIdx(ii);
    Rs = Res(i).R_series(:);
    Cs = Res(i).C_shunt(:);
    if isempty(Rs) || isempty(Cs), continue; end

    Rk = [0; cumsum(Rs)];
    Ck = [0; cumsum(Cs)];
    Rstop = Rstop_each(i);

    Ccum_case_axis = interp1(Rk, Ck, Raxis, 'previous', NaN);

    maskK = (Raxis <= (Rstop + 10*eps(Rstop)));
    dSigC = Ccum_case_axis - Ccum_ref_axis;
    dSigC(~maskK) = NaN;

    dSigC_mat(ii,:) = dSigC(:).';
    dCseg_mat(ii,:) = diff(dSigC(:)).';
end

%% FIG 8: ΔΣC(ΣR) XY (stairs)
figure(8); clf;
set(gcf,'Units','inches','Position',[1.5 1.5 6.2 4.2]);
ax = gca; hold(ax,'on'); box(ax,'on'); grid(ax,'off');
yline(0,'k-','HandleVisibility','off');

for ii = 1:nCase
    i = caseIdx(ii);
    y = dSigC_mat(ii,:);
    m = isfinite(y);
    if nnz(m) < 2, continue; end
    stairs(ax, Raxis(m), y(m), 'Color', colors(i,:), 'LineWidth', 1.2);
end
xlabel('\Sigma R_{\theta} (K/W)','Interpreter','tex');
ylabel('\Delta\Sigma C(\Sigma R) (J/K)','Interpreter','tex');
title('\Delta\Sigma C(\Sigma R) = \Sigma C_{case} - \Sigma C_{ref} (overlap safe)','Interpreter','tex');
legend(ax, names(caseIdx), 'Interpreter','none', 'Location','bestoutside');
xlim(ax, [0 max(Raxis)]);
ylim(ax, [-1000 1000]);

%% FIG 9: ΔΣC heatmap
figure(9); clf;
set(gcf,'Units','inches','Position',[1.5 1.5 9.0 4.4]);
ax = gca; box(ax,'on');

h = imagesc(ax, Raxis, 1:nCase, dSigC_mat);
set(ax,'YDir','normal');
xlabel('\Sigma R_{\theta} (K/W)','Interpreter','tex');
ylabel('Case index (see labels)','Interpreter','tex');
title('\Delta\Sigma C heatmap (case minus reference; NaN masked)','Interpreter','tex');
cb = colorbar; cb.Label.String = 'J/K';
set(h, 'AlphaData', isfinite(dSigC_mat));
ax.Color = [0.85 0.85 0.85];
caxis(ax, [-1000 1000]);
yticks(1:nCase);
yticklabels(truncate_names(names(caseIdx), 40));
grid(ax,'off');

%% FIG 10: ΔC incremental heatmap (segment wise)
Rmid = 0.5*(Raxis(1:end-1) + Raxis(2:end));

figure(10); clf;
set(gcf,'Units','inches','Position',[1.5 1.5 9.0 4.4]);
ax = gca; box(ax,'on');

h = imagesc(ax, Rmid, 1:nCase, dCseg_mat);
set(ax,'YDir','normal');
xlabel('\Sigma R_{\theta} segment midpoint (K/W)','Interpreter','tex');
ylabel('Case index (see labels)','Interpreter','tex');
title('\Delta C incremental across \SigmaR segments (case minus reference)','Interpreter','tex');
cb = colorbar; cb.Label.String = 'J/K';
set(h, 'AlphaData', isfinite(dCseg_mat));
ax.Color = [0.85 0.85 0.85];
caxis(ax, [-1000 1000]);
yticks(1:nCase);
yticklabels(truncate_names(names(caseIdx), 40));
grid(ax,'off');

%% FIG 11: ΔC incremental XY (stem)
figure(11); clf;
set(gcf,'Units','inches','Position',[1.5 1.5 6.2 4.2]);
ax = gca; hold(ax,'on'); box(ax,'on'); grid(ax,'off');
yline(0,'k-','HandleVisibility','off');

for ii = 1:nCase
    i = caseIdx(ii);
    y = dCseg_mat(ii,:);
    m = isfinite(y);
    if nnz(m) < 2, continue; end
    stem(ax, Rmid(m), y(m), 'filled', 'Color', colors(i,:), 'LineWidth', 1.0);
end
xlabel('\Sigma R_{\theta} segment midpoint (K/W)','Interpreter','tex');
ylabel('\Delta C (J/K)','Interpreter','tex');
title('\Delta C across \SigmaR segments (diff of \Delta\SigmaC)','Interpreter','tex');
legend(ax, names(caseIdx), 'Interpreter','none', 'Location','bestoutside');
xlim(ax, [0 max(Raxis)]);
ylim(ax, [-1000 1000]);

%% FIG 13: ΔC as piecewise constant over ΣR segments (stairs)
figure(13); clf;
set(gcf,'Units','inches','Position',[1.5 1.5 6.2 4.2]);
ax = gca; hold(ax,'on'); box(ax,'on'); grid(ax,'off');
yline(0,'k-','HandleVisibility','off');

for ii = 1:nCase
    i = caseIdx(ii);
    y = dCseg_mat(ii,:);          % length nSeg
    m = isfinite(y);
    if nnz(m) < 1, continue; end

    yfull = y(:);
    yfull(~m) = NaN;

    % "post": y(k) applies on [Raxis(k), Raxis(k+1))
    stairs(ax, Raxis, [yfull(:); yfull(end)], 'Color', colors(i,:), 'LineWidth', 1.2);
end

xlabel('\Sigma R_{\theta} (K/W)','Interpreter','tex');
ylabel('\Delta C (J/K)','Interpreter','tex');
title('\Delta C across \SigmaR segments (case minus reference), stairs','Interpreter','tex');
legend(ax, names(caseIdx), 'Interpreter','none', 'Location','bestoutside');
xlim(ax, [0 max(Raxis)]);
ylim(ax, [-1000 1000]);

%% ---------------- Export figures ----------------
exportgraphics(figure(1),  fullfile(outDir,'Fig1_Zth_overlays.png'), 'Resolution', 300);
exportgraphics(figure(3),  fullfile(outDir,'Fig3_PE_overlays.png'),  'Resolution', 300);
exportgraphics(figure(4),  fullfile(outDir,'Fig4_TCS_Ri_sticks.png'),'Resolution', 300);
exportgraphics(figure(5),  fullfile(outDir,'Fig5_TCS_dR.png'),       'Resolution', 300);
exportgraphics(figure(6),  fullfile(outDir,'Fig6_TCS_Rcum.png'),     'Resolution', 300);
exportgraphics(figure(7),  fullfile(outDir,'Fig7_CSF_overlays.png'), 'Resolution', 300);
exportgraphics(figure(8),  fullfile(outDir,'Fig8_dSigC_xy.png'),     'Resolution', 300);
exportgraphics(figure(9),  fullfile(outDir,'Fig9_dSigC_heatmap.png'),'Resolution', 300);
exportgraphics(figure(10), fullfile(outDir,'Fig10_dC_heatmap.png'),  'Resolution', 300);
exportgraphics(figure(11), fullfile(outDir,'Fig11_dC_xy.png'),       'Resolution', 300);
exportgraphics(figure(13), fullfile(outDir,'Fig13_dC_xy_pm1000.png'), 'Resolution', 300);

fprintf('Exported PNG figures to:\n  %s\n', outDir);

end

%% =====================================================================
% HELPERS
%% =====================================================================

function P = default_params()
% default_params
% Centralized parameter block for reproducibility.

P = struct();

% File filters for uigetfile dialogs
P.fileFilter = { ...
    '*.txt;*.dat;*.csv', 'Text/Dat/CSV files (*.txt, *.dat, *.csv)'; ...
    '*.*',               'All files (*.*)'};

% Foster NNLS settings
% Tau grid spans:
%   tau_min = min(tFit) * tau_min_factor
%   tau_max = max(tFit) * tau_max_factor
% using n_tau log spaced samples.
P.tau_min_factor = 0.05;
P.tau_max_factor = 1.2;
P.n_tau          = 500;

% Pruning threshold (relative to max residue)
% Keep only branches with:
%   R_i >= prune_tol_rel * max(R)
P.prune_tol_rel  = 3e-3;

% Hard cap on number of retained Foster branches to avoid polynomial blow up
P.max_foster_branches = 60;

% Reduce the number of points used in NNLS fit (log subsampling)
P.max_fit_points = 6000;

% Cauer II conversion controls
P.tol_poly              = 1e-15;
P.cauer_use_scaling     = true;
P.cauer_scale_floor     = 1e-9;
P.cauer_norm_each_stage = true;

% Enforce positivity (passivity)
P.enforce_positive      = true;
P.pos_floor_R           = 1e-12;
P.pos_floor_C           = 1e-18;

% Percent error denominator floor
P.z_den_floor = 1e-12;

% Plotting
P.maxSubplots = 12;

% Knot tolerance for union axis in ΔΣC mapping
P.tolKnot = 1e-12;
end

function A = load_two_col(fname)
% load_two_col
% Robust numeric loading for two column inputs.
%
% Strategy:
%   1) Try readmatrix (handles many numeric formats)
%   2) Fall back to readtable then table2array
%   3) If more than two columns exist, choose the first two columns with at
%      least five finite values each.

try
    M = readmatrix(fname);
catch
    T = readtable(fname, 'FileType','text');
    M = table2array(T);
end

if isempty(M) || size(M,2) < 2
    error('File "%s" did not yield at least 2 numeric columns.', fname);
end

colOK = false(1, size(M,2));
for j = 1:size(M,2)
    colOK(j) = nnz(isfinite(M(:,j))) >= 5;
end
idx = find(colOK);
if numel(idx) < 2
    idx = 1:min(2,size(M,2));
end
A = M(:, idx(1:2));
end

function [t, z] = interpret_col2(tRaw, yRaw, col2Mode, Power_W)
% interpret_col2
% Converts the input column 2 into thermal impedance z(t) [K/W].
%
% Cases:
%   - Zth (K/W):        z = y
%   - DeltaT (C or K):  z = y / Power_W
%   - Temperature T:    DeltaT = y - y(1), z = DeltaT / Power_W
%
% This function does not apply the cooling conversion. Cooling conversion is
% applied later in the main script.

t = tRaw(:);
y = yRaw(:);

m = isfinite(t) & isfinite(y);
t = t(m); y = y(m);

if strcmpi(col2Mode, 'Zth (K/W)')
    z = y;

elseif strcmpi(col2Mode, 'DeltaT (C or K)')
    z = y ./ Power_W;

else
    dT = y - y(1);
    z  = dT ./ Power_W;
end
end

function [t, z] = preprocess_xy(t, z)
% preprocess_xy
% Cleans and standardizes {t,z}:
%   - enforce t > 0
%   - remove NaN and Inf
%   - sort by time
%   - merge duplicate times by averaging z

t = t(:); z = z(:);
m = isfinite(t) & isfinite(z) & (t > 0);
t = t(m); z = z(m);

[t, ord] = sort(t);
z = z(ord);

[tU, ~, ic] = unique(t, 'stable');
zU = accumarray(ic, z, [], @mean);

t = tU; z = zU;
end

function R = empty_result_struct()
% empty_result_struct
% Defines all output fields to keep downstream code robust.

R = struct();
R.name = '';
R.t = [];
R.Z = [];

% Foster
R.Tau = [];
R.R_foster = [];
R.C_foster = [];
R.Z_foster = [];
R.rmseF = nan;

% Pruning info
R.keep_mask = [];
R.Tau_pruned = [];
R.R_pruned = [];

% Cauer II
R.R_series = [];
R.C_shunt  = [];
R.R_cum    = [];
R.C_cum    = [];
R.Z_cauer  = [];
R.rmseC    = nan;

% Signed percent error (Cauer)
R.peC = [];

% Time constant spectrum (derived from Foster residues)
R.TCS = struct('tau',[],'Ri',[],'Ci',[],'dR_dlog10tau',[],'Rcum',[]);
end

function R = extract_one(t, Z, name, P)
% extract_one
% Performs the full identification pipeline for a single dataset:
%   1) NNLS deconvolution on fixed τ grid to obtain Foster residues R_i
%   2) Convert to Foster capacitances C_i = τ_i / R_i
%   3) Prune small residues and cap branch count
%   4) Convert Foster to stable Cauer II ladder
%   5) Simulate Cauer step response Z_cauer(t)
%   6) Compute RMSE and percent error
%   7) Build time constant spectra outputs
%
% See top of file for model equations.

R = empty_result_struct();
R.name = name;
R.t = t(:);
R.Z = Z(:);

% Optional log subsampling to control NNLS cost (preserves decades)
[tFit, ZFit] = subsample_for_fit(t, Z, P.max_fit_points);

% Build log spaced τ grid
tau_min = max(min(tFit)*P.tau_min_factor, 1e-12);
tau_max = max(tFit)*P.tau_max_factor;
Tau = logspace(log10(tau_min), log10(tau_max), P.n_tau).';

% NNLS kernel for a unit step response in Foster form:
%   Z(t_k) ≈ Σ_i R_i (1 - exp(-t_k/τ_i))
H = 1 - exp(-tFit ./ Tau.');      % size: Nt x Ntau
R_full = lsqnonneg(H, ZFit);      % enforce R_i >= 0

% Foster capacitances from τ_i = R_i C_i
R_eps = max(R_full, eps);
C_foster = Tau ./ R_eps;

% Foster fit on full time vector for honest error metrics
Hfull = 1 - exp(-t ./ Tau.');
Z_foster = Hfull * R_full;
rmseF = sqrt(mean((Z_foster - Z).^2));

% Time constant spectrum derived from the full residues (before pruning)
TCS = time_constant_spectrum_from_foster(Tau, R_full);

% Store Foster results
R.Tau      = Tau;
R.R_foster = R_full;
R.C_foster = C_foster;
R.Z_foster = Z_foster;
R.rmseF    = rmseF;
R.TCS      = TCS;

% Prune small residues
keep = R_full >= P.prune_tol_rel * max(R_full);
if ~any(keep)
    [~, imax] = max(R_full);
    keep(imax) = true;
end

% Cap number of kept branches to control polynomial degree during Cauer synthesis
if nnz(keep) > P.max_foster_branches
    [~, idxSort] = sort(R_full, 'descend');
    keep(:) = false;
    keep(idxSort(1:P.max_foster_branches)) = true;
end

Tau_p = Tau(keep);
R_p   = R_full(keep);

R.keep_mask  = keep;
R.Tau_pruned = Tau_p;
R.R_pruned   = R_p;

% Convert Foster to Cauer II ladder
Cauer = foster_to_cauer_RC_cauerII( ...
    Tau_p, R_p, P.tol_poly, ...
    P.cauer_use_scaling, P.cauer_scale_floor, ...
    P.cauer_norm_each_stage, P.enforce_positive, ...
    P.pos_floor_R, P.pos_floor_C);

Rs = Cauer.R_series(:);
Cs = Cauer.C_shunt(:);

bad = isempty(Rs) || isempty(Cs) || numel(Rs) ~= numel(Cs) || ...
      any(~isfinite(Rs)) || any(~isfinite(Cs)) || any(Rs < 0) || any(Cs < 0);

if bad
    warning('Cauer conversion failed for "%s". Try reducing max_foster_branches (currently %d).', ...
        name, P.max_foster_branches);
    R.R_series = [];
    R.C_shunt  = [];
    R.R_cum    = [];
    R.C_cum    = [];
    R.Z_cauer  = nan(size(t));
    R.rmseC    = nan;
    R.peC      = nan(size(t));
    return
end

% Floors to protect downstream numerics
Rs = max(Rs, P.pos_floor_R);
Cs = max(Cs, P.pos_floor_C);

R_cum = cumsum(Rs);
C_cum = cumsum(Cs);

% Simulate Cauer ladder step response
Z_cauer = simulate_cauer_safe(Rs, Cs, t);

rmseC = sqrt(mean((Z_cauer - Z).^2));

den = max(abs(Z), P.z_den_floor);
peC = 100 * (Z_cauer - Z) ./ den;

% Store Cauer results
R.R_series = Rs;
R.C_shunt  = Cs;
R.R_cum    = R_cum;
R.C_cum    = C_cum;
R.Z_cauer  = Z_cauer;
R.rmseC    = rmseC;
R.peC      = peC;
end

function [tFit, zFit] = subsample_for_fit(t, z, maxN)
% subsample_for_fit
% Log spaced index subsampling to reduce NNLS cost while preserving decades.

t = t(:); z = z(:);
n = numel(t);

if ~isfinite(maxN) || maxN <= 0 || n <= maxN
    tFit = t; zFit = z;
    return
end

idx = unique(round(logspace(log10(1), log10(n), maxN)));
idx = max(min(idx, n), 1);

tFit = t(idx);
zFit = z(idx);
end

function s = truncate_names(names, maxLen)
% truncate_names
% Shortens long filenames for heatmap tick labels.

s = cell(size(names));
for i = 1:numel(names)
    a = char(names{i});
    if numel(a) <= maxLen
        s{i} = a;
    else
        s{i} = ['...' a(end-(maxLen-4):end)];
    end
end
end

function [x, y] = csf_stair_xy(Rcum, Ccum, verticalFirst)
% csf_stair_xy
% Builds a stair polyline for the cumulative structure function.
%
% Inputs:
%   Rcum: cumulative resistances (cumsum of series R)
%   Ccum: cumulative capacitances (cumsum of shunt C)
%   verticalFirst:
%     true  -> "up then over" at each node (right continuous)
%     false -> "over then up" at each node (left continuous)

Rcum = Rcum(:);
Ccum = Ccum(:);

R = [0; Rcum];
C = [0; Ccum];

n = numel(R);
x = zeros(2*n-1,1);
y = zeros(2*n-1,1);

x(1) = R(1); y(1) = C(1);
ii = 2;

for k = 2:n
    if verticalFirst
        x(ii) = R(k-1); y(ii) = C(k); ii = ii + 1;
        x(ii) = R(k);   y(ii) = C(k); ii = ii + 1;
    else
        x(ii) = R(k);   y(ii) = C(k-1); ii = ii + 1;
        x(ii) = R(k);   y(ii) = C(k);   ii = ii + 1;
    end
end

x = x(1:ii-1);
y = y(1:ii-1);
end

function Z = simulate_cauer_safe(Rs, Cs, t)
% simulate_cauer_safe
% Collapses any zero C nodes (optional) before simulating to avoid numerical
% singularities in the state matrix.

[Rs_eff, Cs_eff] = collapse_zeroC_ladder(Rs, Cs, 0);
Z = cauer_step_response(Rs_eff, Cs_eff, t);
end

function [Rs_eff, Cs_eff] = collapse_zeroC_ladder(Rs, Cs, C_floor)
% collapse_zeroC_ladder
% Merges consecutive series resistances until a capacitance above C_floor
% is encountered, then emits a node.

Rs = Rs(:); Cs = Cs(:);
assert(numel(Rs)==numel(Cs), 'Rs and Cs must match length.');

Rs_eff = [];
Cs_eff = [];

Racc = 0;
for i = 1:numel(Rs)
    Racc = Racc + Rs(i);
    if isfinite(Cs(i)) && (Cs(i) > C_floor)
        Rs_eff(end+1,1) = Racc; %#ok<AGROW>
        Cs_eff(end+1,1) = Cs(i); %#ok<AGROW>
        Racc = 0;
    end
end

if Racc > 0
    if isempty(Rs_eff)
        Rs_eff = Racc;
        Cs_eff = 1e-18;
    else
        Rs_eff(end) = Rs_eff(end) + Racc;
    end
end

Cs_eff = max(Cs_eff, 1e-18);
end

function z = cauer_step_response(Rs, Cs, t)
% cauer_step_response
% Computes the step response Zth(t) of a Cauer ladder using a linear state
% space model of the nodal temperatures.
%
% Physical interpretation:
%   Rs are thermal resistances between nodes.
%   Cs are thermal capacitances to ground at each node.
%   Input is a unit step heat flow at the first node.
%
% Governing ODE form:
%   C * dT/dt = -G * T + u * e1
% where:
%   T is node temperature vector
%   C is diagonal matrix of Cs
%   G is conductance Laplacian built from g_i = 1/R_i
%   e1 injects heat at node 1
%
% Output:
%   Z(t) = T1(t) for unit step input power.
%
% Implementation:
%   - Form A = -C^{-1} G, B = C^{-1} e1
%   - Solve T(t) = ∫_0^t exp(A (t-τ)) B dτ
%   - Use eigen decomposition for moderate N

Rs = Rs(:);
Cs = Cs(:);
t  = t(:);

if numel(Rs) ~= numel(Cs)
    error('cauer_step_response: Rs and Cs must have same length.');
end

N = numel(Cs);
if N == 0
    z = zeros(size(t));
    return
end

g = 1 ./ max(Rs, eps);
Cmat = spdiags(Cs, 0, N, N);

main = zeros(N,1);
offm = zeros(N-1,1);
offp = zeros(N-1,1);

if N == 1
    main(1) = g(1);
else
    main(1) = g(1);
    offp(1) = -g(1);

    for i = 2:N-1
        main(i)   = g(i-1) + g(i);
        offm(i-1) = -g(i-1);
        offp(i)   = -g(i);
    end

    main(N)   = g(N-1) + g(N);
    offm(N-1) = -g(N-1);
end

V = [[offm; 0], main, [0; offp]];
G = spdiags(V, [-1 0 1], N, N);

e1 = zeros(N,1);
e1(1) = 1;

A  = - (Cmat \ G);
Bv =   (Cmat \ e1);

[Vmodal, Lam] = eig(full(A));
lam   = diag(Lam);
VinvB = Vmodal \ Bv;

z = zeros(numel(t),1);
for k = 1:numel(t)
    tk = t(k);
    phi = zeros(N,1);

    small = abs(lam) < 1e-14;
    phi(~small) = (exp(lam(~small)*tk) - 1) ./ lam(~small);
    phi(small)  = tk;

    T = Vmodal * (phi .* VinvB);
    z(k) = T(1);
end
end

function Cauer = foster_to_cauer_RC_cauerII( ...
    Tau, R, tol, use_scaling, scale_floor, norm_each, enforce_pos, floor_R, floor_C)
% foster_to_cauer_RC_cauerII
% Converts a Foster model (τ_i, R_i) into a Cauer II ladder.
%
% Foster impedance:
%   Z(s) = Σ_i  R_i / (1 + s τ_i)
%
% Implementation steps:
%   1) Build denominator polynomial:
%        D(s) = Π_i (1 + τ_i s)
%   2) Build numerator polynomial:
%        N(s) = Σ_i R_i Π_{j≠i} (1 + τ_j s)
%   3) Perform a continued fraction extraction to obtain alternating C and R:
%        C_k from ratio of leading coefficients of D and N
%        then R_k from ratio of leading coefficients of N and updated D
%
% This is a standard rational synthesis approach; positivity floors are used to
% enforce passivity and avoid sign flips due to numerical noise.

if nargin < 3, tol = 1e-12; end
if nargin < 4, use_scaling = true; end
if nargin < 5, scale_floor = 1e-9; end
if nargin < 6, norm_each = true; end
if nargin < 7, enforce_pos = true; end
if nargin < 8, floor_R = 1e-12; end
if nargin < 9, floor_C = 1e-18; end

Tau = Tau(:);
R   = R(:);
Nbr = numel(R);
assert(numel(Tau)==Nbr && Nbr>=1, 'Tau and R must match.');

if use_scaling
    tau_scale = max(geom_mean_pos(Tau), scale_floor);
    Tau_s = Tau / tau_scale;
else
    tau_scale = 1;
    Tau_s = Tau;
end

D = 1;
for i = 1:Nbr
    D = conv(D, [1, Tau_s(i)]);
end

Npoly = 0;
for i = 1:Nbr
    Dj = 1;
    for j = 1:Nbr
        if j == i, continue; end
        Dj = conv(Dj, [1, Tau_s(j)]);
    end
    Npoly = poly_add_asc(Npoly, R(i)*Dj);
end

if norm_each
    [Npoly, D] = normalize_pair_lead(Npoly, D, tol);
end

Ncur = Npoly;
Dcur = D;
R_series = [];
C_shunt  = [];

for stage = 1:(2*Nbr+2)
    Ncur = trim_lead_asc(Ncur, tol);
    Dcur = trim_lead_asc(Dcur, tol);
    if isempty(Ncur) || isempty(Dcur), break; end

    if norm_each
        [Ncur, Dcur] = normalize_pair_lead(Ncur, Dcur, tol);
    end

    a_top = Ncur(end);
    b_top = Dcur(end);
    if abs(a_top) < tol || abs(b_top) < tol, break; end

    % Extract a C stage
    Ck_s = b_top / a_top;
    Ck   = tau_scale * Ck_s;

    if enforce_pos && Ck <= 0
        Ck   = max(floor_C, abs(Ck));
        Ck_s = Ck / tau_scale;
    end
    C_shunt(end+1,1) = Ck;

    % Update D: D' = D - (s*Ck)*N  in ascending power representation
    Dprime = poly_add_asc(Dcur, -conv(Ncur, [0, Ck_s]));
    Dprime = trim_lead_asc(Dprime, tol);
    if isempty(Dprime) || abs(Dprime(end)) < tol, break; end

    if norm_each
        [Ncur, Dprime] = normalize_pair_lead(Ncur, Dprime, tol);
    end

    % Extract an R stage
    Rk = Ncur(end) / Dprime(end);
    if enforce_pos && Rk <= 0
        Rk = max(floor_R, abs(Rk));
    end
    R_series(end+1,1) = Rk;

    % Update N: N_next = N - Rk*D'
    Nnext = poly_add_asc(Ncur, -Rk*Dprime);
    Nnext = trim_lead_asc(Nnext, tol);

    Ncur  = Nnext;
    Dcur  = Dprime;

    if isempty(Ncur) || all(abs(Ncur) < tol), break; end
end

if enforce_pos
    R_series(R_series < 0) = 0;
    C_shunt(C_shunt   < 0) = 0;
end

Cauer = struct('R_series', R_series, 'C_shunt', C_shunt, ...
    'notes', sprintf('Cauer II (scaled=%d, norm=%d, pos=%d, tau_scale=%.3g)', ...
    use_scaling, norm_each, enforce_pos, tau_scale));
end

function g = geom_mean_pos(x)
x = x(:);
if any(x <= 0)
    error('geom_mean_pos: entries must be > 0');
end
g = exp(mean(log(x)));
end

function [N2, D2] = normalize_pair_lead(N, D, tol)
N = trim_lead_asc(N, tol);
D = trim_lead_asc(D, tol);
c = D(end);
if abs(c) < tol
    N2 = N; D2 = D;
else
    N2 = N / c;
    D2 = D / c;
end
end

function P = trim_lead_asc(P, tol)
P = P(:).';
if isempty(P), return; end
while numel(P) > 1 && abs(P(end)) < tol
    P(end) = [];
end
P(abs(P) < tol) = 0;
end

function R = poly_add_asc(A, B)
A = A(:).'; B = B(:).';
m = max(numel(A), numel(B));
R = zeros(1,m);
R(1:numel(A)) = R(1:numel(A)) + A;
R(1:numel(B)) = R(1:numel(B)) + B;
end

function TCS = time_constant_spectrum_from_foster(Tau, R)
% time_constant_spectrum_from_foster
% Converts Foster residues into useful spectrum views.
%
% Inputs:
%   Tau: time constants τ_i
%   R:   Foster residues R_i
%
% Outputs:
%   TCS.tau: τ_i
%   TCS.Ri:  R_i
%   TCS.Ci:  C_i = τ_i / R_i
%   TCS.dR_dlog10tau: R_i / Δlog10(τ)_i  (piecewise constant density per decade)
%   TCS.Rcum: cumulative sum of R_i after sorting by τ

Tau = Tau(:);
R   = R(:);

TCS = struct('tau',[],'Ri',[],'Ci',[],'dR_dlog10tau',[],'Rcum',[]);
if isempty(Tau) || isempty(R) || numel(Tau) ~= numel(R), return; end

m = isfinite(Tau) & isfinite(R) & (Tau > 0) & (R >= 0);
Tau = Tau(m);
R   = R(m);

if numel(Tau) < 2
    Ci = nan(size(R));
    if ~isempty(R) && R(1) > 0, Ci(1) = Tau(1)/R(1); end
    TCS.tau = Tau; TCS.Ri = R; TCS.Ci = Ci;
    TCS.dR_dlog10tau = nan(size(R));
    TCS.Rcum = cumsum(R);
    return
end

[Tau, ord] = sort(Tau, 'ascend');
R = R(ord);

log10tau = log10(Tau);
mid = 0.5*(log10tau(1:end-1) + log10tau(2:end));

edges = zeros(numel(Tau)+1,1);
edges(2:end-1) = mid;
edges(1)   = log10tau(1) - (mid(1) - log10tau(1));
edges(end) = log10tau(end) + (log10tau(end) - mid(end));

binw = diff(edges);
binw(binw <= 0) = median(binw(binw > 0));

dR_dlog10tau = R ./ binw;

Ci = nan(size(R));
mp = (R > 0);
Ci(mp) = Tau(mp) ./ R(mp);

TCS.tau = Tau;
TCS.Ri  = R;
TCS.Ci  = Ci;
TCS.dR_dlog10tau = dR_dlog10tau;
TCS.Rcum = cumsum(R);
end

function xU = unique_tol(x, tol)
% unique_tol
% Unique values with relative tolerance to avoid creating nearly identical knots.

x = x(:);
x = x(isfinite(x));
x = sort(x);
if isempty(x), xU = x; return; end
keep = true(size(x));
for i = 2:numel(x)
    if abs(x(i)-x(i-1)) <= tol*max(1,abs(x(i-1)))
        keep(i) = false;
    end
end
xU = x(keep);
end

function export_cauer_outputs(outFolder, baseName, t, Zpred, Rseries, Cshunt)
% export_cauer_outputs
% Writes two tab delimited text files per input dataset:
%   1) time vs predicted Zth(t) from the extracted Cauer ladder
%   2) extracted Cauer ladder parameters (R_series, C_shunt)
%
% Files are written in outFolder and use the input filename stem:
%   <stem>_ZthPred_Cauer.txt
%   <stem>_Cauer_RC.txt

if ~exist(outFolder,'dir'), mkdir(outFolder); end

[~, stem, ~] = fileparts(baseName);

% Predicted Zth(t)
f1 = fullfile(outFolder, sprintf('%s_ZthPred_Cauer.txt', stem));
fid = fopen(f1,'w');
if fid < 0, warning('Could not write %s', f1); return; end
fprintf(fid, '# Predicted Zth(t) from Cauer ladder\n');
fprintf(fid, '# Columns: t_s\tZthPred_K_per_W\n');
fprintf(fid, '%.12e\t%.12e\n', [t(:), Zpred(:)].');
fclose(fid);

% Cauer RC ladder
f2 = fullfile(outFolder, sprintf('%s_Cauer_RC.txt', stem));
fid = fopen(f2,'w');
if fid < 0, warning('Could not write %s', f2); return; end
fprintf(fid, '# Cauer ladder parameters\n');
fprintf(fid, '# Columns: R_series_K_per_W\tC_shunt_J_per_K\n');

if isempty(Rseries) || isempty(Cshunt) || numel(Rseries) ~= numel(Cshunt)
    fclose(fid);
    return
end

fprintf(fid, '%.12e\t%.12e\n', [Rseries(:), Cshunt(:)].');
fclose(fid);
end