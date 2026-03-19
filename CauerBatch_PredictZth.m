function CauerBatch_PredictZth_Overlay()
% CauerBatch_PredictZth_Overlay
%
% Standalone MATLAB tool:
%   - Select 1 to many Cauer ladder RC files (R in col1, C in col2)
%   - Predict Zth(t) for each ladder (unit step input power at node 1)
%   - Plot ALL predicted Zth(t) curves on ONE figure (overlay)
%   - Figure pops up (visible), with log-log axes
%   - Export ONE overlay figure as vector PDF (-painters) and 600 dpi PNG
%   - Export per-file predicted Zth(t) as text (optional, kept on)
%
% INPUT file format (per ladder file):
%   col1: R_series [K/W]
%   col2: C_shunt  [J/K]
%
% OUTPUTS (written to the same folder as the FIRST selected file):
%   Overlay_ZthPred_fromCauer.pdf   (vector, Illustrator-editable)
%   Overlay_ZthPred_fromCauer.png   (600 dpi)
%   For each file:
%     <stem>_ZthPred_fromCauer.txt  (t_s, ZthPred_K_per_W)

clc; close all;

%% ---------------- Select one or many Cauer RC files ----------------
[fileList, inPath] = uigetfile( ...
    {'*.txt;*.dat;*.csv','Cauer RC files (*.txt, *.dat, *.csv)'; '*.*','All files'}, ...
    'Select one or more Cauer ladder RC files', ...
    'MultiSelect','on');

if isequal(fileList,0)
    disp('Cancelled.');
    return
end
if ischar(fileList), fileList = {fileList}; end

%% ---------------- Figure sizing (inches) ----------------
ansFig = inputdlg( ...
    {'Figure width (in):','Figure height (in):'}, ...
    'Figure size', 1, {'3.5','3.5'} );

if isempty(ansFig)
    disp('Cancelled.');
    return
end
figW = str2double(ansFig{1});
figH = str2double(ansFig{2});
if ~isfinite(figW) || ~isfinite(figH) || figW <= 0 || figH <= 0
    error('Invalid figure size.');
end

%% ---------------- Time grid settings ----------------
[tmin_suggest, tmax_suggest] = suggest_time_range_from_files(inPath, fileList);

ansT = inputdlg( ...
    { ...
      't_min (s) for Zth prediction (log grid):', ...
      't_max (s) for Zth prediction (log grid):', ...
      'Number of time points (e.g., 2000):' ...
    }, ...
    'Time grid settings', 1, ...
    {num2str(tmin_suggest, '%.3g'), num2str(tmax_suggest, '%.3g'), '10000'} );

if isempty(ansT)
    disp('Cancelled.');
    return
end
t_min = str2double(ansT{1});
t_max = str2double(ansT{2});
Nt    = round(str2double(ansT{3}));

if ~isfinite(t_min) || ~isfinite(t_max) || t_min <= 0 || t_max <= t_min
    error('Invalid time range. Need t_min > 0 and t_max > t_min.');
end
if ~isfinite(Nt) || Nt < 50
    error('Nt must be >= 50.');
end

t = logspace(log10(t_min), log10(t_max), Nt).';

%% ---------------- Predict Zth(t) for all ladders ----------------
nF = numel(fileList);
Zpred_all = cell(nF,1);
stem_all  = cell(nF,1);

fprintf('Predicting Zth(t) from %d Cauer ladder file(s)...\n', nF);

for k = 1:nF
    fname = fileList{k};
    ffull = fullfile(inPath, fname);

    [R_series, C_shunt] = load_cauer_rc(ffull);
    [R_eff, C_eff]      = collapse_zeroC_ladder(R_series, C_shunt, 0);

    Zpred = cauer_step_response(R_eff, C_eff, t);

    Zpred_all{k} = Zpred;
    [~, stem, ~] = fileparts(fname);
    stem_all{k}  = stem;

    % Per-file predicted Zth(t) export (kept; comment out if undesired)
    export_zth_pred(inPath, fname, t, Zpred);

    fprintf('  [%d/%d] %s  (N=%d nodes)\n', k, nF, fname, numel(C_eff));
end

%% ---------------- ONE overlay figure (pops up) ----------------
fig = figure('Visible','on');  % pops up
set(fig,'Units','inches','Position',[1.0 1.0 figW figH],'Renderer','painters');
ax = axes(fig);
hold(ax,'on'); box(ax,'on'); grid(ax,'off');

% Exact colors requested earlier (optional): warm/cool pair for 2 curves only.
% For >2 curves, fall back to lines().
if nF == 2
    colors = [hex2rgb('#f1a340'); hex2rgb('#998ec3')];
else
    colors = lines(max(nF,7));
end

for k = 1:nF
    z = Zpred_all{k};
    if isempty(z), continue; end
    loglog(ax, t, max(z, eps), 'LineWidth', 1.4, 'Color', colors(k,:));
end

set(ax,'XScale','log','YScale','log');  % force log-log
xlabel(ax, 'On-time, t_{on} (s)', 'Interpreter','tex');
ylabel(ax, 'Predicted Z_{th}(t_{on}) (K/W)', 'Interpreter','tex');
title(ax, 'Predicted Z_{th}(t) overlays from Cauer ladders', 'Interpreter','tex');
legend(ax, stem_all, 'Interpreter','none', 'Location','bestoutside');

%% ---------------- Export ONE overlay figure ----------------
pdfPath = fullfile(inPath, 'Overlay_ZthPred_fromCauer.pdf');
pngPath = fullfile(inPath, 'Overlay_ZthPred_fromCauer.png');

print(fig, pdfPath, '-dpdf', '-r600', '-painters');   % vector PDF
exportgraphics(fig, pngPath, 'Resolution', 600);      % raster backup

fprintf('Saved overlay figure:\n  %s\n  %s\n', pdfPath, pngPath);

end

%% =====================================================================
% Helpers
%% =====================================================================

function [tmin_suggest, tmax_suggest] = suggest_time_range_from_files(inPath, fileList)
% Suggest a sensible time span using tau_i = R_i*C_i across all files.

tau_all = [];

for k = 1:numel(fileList)
    ffull = fullfile(inPath, fileList{k});
    try
        [R, C] = load_cauer_rc(ffull);
        m = isfinite(R) & isfinite(C) & (R > 0) & (C > 0);
        tau = R(m) .* C(m);
        tau_all = [tau_all; tau(:)]; %#ok<AGROW>
    catch
    end
end

tau_all = tau_all(isfinite(tau_all) & tau_all > 0);

if isempty(tau_all)
    tmin_suggest = 1e-6;
    tmax_suggest = 1e2;
else
    tmin_suggest = max(1e-12, 0.01 * min(tau_all));
    tmax_suggest = 100 * max(tau_all);
    if tmax_suggest <= tmin_suggest
        tmin_suggest = 1e-6;
        tmax_suggest = 1e2;
    end
end
end

function [R_series, C_shunt] = load_cauer_rc(fname)
% Loads 2-column ladder file: R (col1), C (col2). Filters finite rows.

M = readmatrix(fname);

if isempty(M) || size(M,2) < 2
    error('File "%s" did not yield at least 2 numeric columns.', fname);
end

R = M(:,1);
C = M(:,2);

m = isfinite(R) & isfinite(C);
R = R(m);
C = C(m);

if isempty(R)
    error('File "%s" has no finite RC rows.', fname);
end

R_series = R(:);
C_shunt  = C(:);
end

function export_zth_pred(outFolder, baseName, t, Zpred)
% Writes predicted Zth(t) as 2-column tab-delimited text.

[~, stem, ~] = fileparts(baseName);
fout = fullfile(outFolder, sprintf('%s_ZthPred_fromCauer.txt', stem));

fid = fopen(fout,'w');
if fid < 0
    warning('Could not write %s', fout);
    return
end

fprintf(fid, '# Predicted Zth(t) from Cauer ladder (unit step input power)\n');
fprintf(fid, '# Columns: t_s\tZthPred_K_per_W\n');
fprintf(fid, '%.12e\t%.12e\n', [t(:), Zpred(:)].');
fclose(fid);
end

function [Rs_eff, Cs_eff] = collapse_zeroC_ladder(Rs, Cs, C_floor)
% Combines consecutive series resistances until a capacitance > C_floor is found.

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

Rs_eff = max(Rs_eff, 1e-18);
Cs_eff = max(Cs_eff, 1e-18);
end

function z = cauer_step_response(Rs, Cs, t)
% Step response Zth(t) of Cauer ladder with unit step heat input at node 1:
%   C dT/dt = -G T + u e1,  u = 1 W step
%   Zth(t) = T1(t) [K/W]

Rs = Rs(:);
Cs = Cs(:);
t  = t(:);

if numel(Rs) ~= numel(Cs)
    error('cauer_step_response: Rs and Cs must have the same length.');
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

function rgb = hex2rgb(hex)
% hex2rgb Convert hex color (#RRGGBB) to 1x3 RGB in [0,1]
hex = char(hex);
hex = strrep(hex,'#','');
if numel(hex) ~= 6
    error('hex2rgb expects #RRGGBB.');
end
r = hex2dec(hex(1:2));
g = hex2dec(hex(3:4));
b = hex2dec(hex(5:6));
rgb = [r g b] / 255;
end