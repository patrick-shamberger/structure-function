function ZthCompare_ExpVsPred_OverlayPairs()
% ZthCompare_ExpVsPred_OverlayPairs
%
% PURPOSE
% Compare EXPERIMENTAL and PREDICTED thermal impedance curves, Zth(t),
% across multiple matched pairs of datasets.
%
% A "pair" = (1) experimental time vs Zth file, and (2) predicted time vs Zth file.
%
% INPUT FILE FORMAT (both EXP and PRED files)
% Two numeric columns:
%   col 1: time, t [s]
%   col 2: thermal impedance, Zth(t) [K/W]
% Comment lines starting with '#' are allowed.
%
% OUTPUTS (ONLY TWO FIGURES, OVERLAYED ACROSS ALL PAIRS)
%   Figure 1: Zth(t) overlays
%       - EXP curves plotted as SOLID lines
%       - PRED curves plotted as DASHED lines
%       - log-log axes
%
%   Figure 2: Percent error overlays (computed on EXP timebase)
%       PE(t) = 100 * (Zpred_interp(t) - Zexp(t)) / max(|Zexp(t)|, z_den_floor)
%       - semilog-x axis
%
% EXPORTS
% Saves both figures to the folder of the FIRST experimental file:
%   Overlay_Zth_ExpVsPred.pdf   (vector, -painters, 600 dpi)
%   Overlay_Zth_ExpVsPred.png   (600 dpi)
%   Overlay_PE_ExpVsPred.pdf    (vector, -painters, 600 dpi)
%   Overlay_PE_ExpVsPred.png    (600 dpi)
%
% Notes
% - Predicted Zth is interpolated onto the experimental time points for error.
% - If interpolation is undefined outside the predicted time range, PE is NaN there.

clc; close all;

%% ---------------- User settings ----------------
z_den_floor = 1e-4;      % denominator floor for PE
interp_mode = 'pchip';   % 'linear' or 'pchip'

% Number of pairs
ansN = inputdlg({'How many (EXP, PRED) pairs do you want to compare?'}, ...
    'Number of pairs', 1, {'1'});
if isempty(ansN), disp('Cancelled.'); return; end
nPair = str2double(ansN{1});
if ~isfinite(nPair) || nPair < 1 || mod(nPair,1) ~= 0
    error('Number of pairs must be a positive integer.');
end

% Figure size
ansFig = inputdlg({'Figure width (in):','Figure height (in):'}, ...
    'Figure size', 1, {'3.5','3.5'});
if isempty(ansFig), disp('Cancelled.'); return; end
figW = str2double(ansFig{1});
figH = str2double(ansFig{2});
if ~isfinite(figW) || ~isfinite(figH) || figW <= 0 || figH <= 0
    error('Invalid figure size.');
end

%% ---------------- Select files pair-by-pair ----------------
Pairs = repmat(struct( ...
    'name','', ...
    'expPath','', 'expFile','', 'tExp',[], 'zExp',[], ...
    'predPath','', 'predFile','', 'tPred',[], 'zPred',[], ...
    'zPred_i',[], 'pe',[]), nPair, 1);

outFolder = ''; % folder of first EXP file

for k = 1:nPair
    % --- EXP ---
    [expFile, expPath] = uigetfile( ...
        {'*.txt;*.dat;*.csv','2-col files (*.txt, *.dat, *.csv)'; '*.*','All files'}, ...
        sprintf('PAIR %d of %d: Select EXPERIMENTAL time vs Zth file', k, nPair));
    if isequal(expFile,0), disp('Cancelled.'); return; end

    if isempty(outFolder)
        outFolder = expPath; % output folder anchored to first EXP file
    end

    % --- PRED ---
    [predFile, predPath] = uigetfile( ...
        {'*.txt;*.dat;*.csv','2-col files (*.txt, *.dat, *.csv)'; '*.*','All files'}, ...
        sprintf('PAIR %d of %d: Select PREDICTED time vs Zth file', k, nPair));
    if isequal(predFile,0), disp('Cancelled.'); return; end

    % Load data
    expFull  = fullfile(expPath,  expFile);
    predFull = fullfile(predPath, predFile);

    [tE, zE] = load_2col_numeric(expFull);
    [tP, zP] = load_2col_numeric(predFull);

    % Interpolate predicted onto EXP timebase
    zPi = interp1(tP, zP, tE, interp_mode, NaN);

    % Percent error on EXP timebase
    den = max(abs(zE), z_den_floor);
    pe  = 100 * (zPi - zE) ./ den;
    pe(~isfinite(zPi)) = NaN;

    % Labels
    [~, stemE, ~] = fileparts(expFile);
    [~, stemP, ~] = fileparts(predFile);
    pairName = sprintf('Pair %d: EXP=%s | PRED=%s', k, stemE, stemP);

    % Store
    Pairs(k).name    = pairName;
    Pairs(k).expPath = expPath;
    Pairs(k).expFile = expFile;
    Pairs(k).tExp    = tE;
    Pairs(k).zExp    = zE;

    Pairs(k).predPath = predPath;
    Pairs(k).predFile = predFile;
    Pairs(k).tPred    = tP;
    Pairs(k).zPred    = zP;

    Pairs(k).zPred_i = zPi;
    Pairs(k).pe      = pe;
end

%% ---------------- Colors ----------------
if nPair == 2
    colors = [hex2rgb('#f1a340'); hex2rgb('#998ec3')];
else
    colors = lines(max(nPair,7));
end

%% =====================================================================
% FIGURE 1: Zth overlays (EXPERIMENTAL solid, PREDICTED dashed)
%% =====================================================================
fig1 = figure('Visible','on');
set(fig1,'Units','inches','Position',[1.0 1.0 figW figH],'Renderer','painters');
ax1 = axes(fig1);
hold(ax1,'on'); box(ax1,'on'); grid(ax1,'off');

for k = 1:nPair
    c = colors(k,:);

    % EXP (solid)
    loglog(ax1, Pairs(k).tExp, max(Pairs(k).zExp, eps), '-', ...
        'Color', c, 'LineWidth', 1, ...
        'DisplayName', ['EXPERIMENTAL: ' Pairs(k).name]);

    % PRED (dashed)
    loglog(ax1, Pairs(k).tPred, max(Pairs(k).zPred, eps), '--', ...
        'Color', c, 'LineWidth', 1, ...
        'DisplayName', ['PREDICTED:   ' Pairs(k).name]);
end

xlabel(ax1, 't (s)', 'Interpreter','tex');
ylabel(ax1, 'Z_{th}(t) (K/W)', 'Interpreter','tex');
title(ax1, 'Z_{th}(t) overlays (EXPERIMENTAL solid, PREDICTED dashed)', 'Interpreter','tex');
set(ax1,'XScale','log','YScale','log');
legend(ax1, 'Interpreter','none', 'Location','bestoutside');

%% =====================================================================
% FIGURE 2: Percent error overlays (computed on EXP timebase)
%% =====================================================================
fig2 = figure('Visible','on');
set(fig2,'Units','inches','Position',[1.0 1.0 figW figH],'Renderer','painters');
ax2 = axes(fig2);
hold(ax2,'on'); box(ax2,'on'); grid(ax2,'off');
yline(ax2, 0, 'k-', 'HandleVisibility','off');

for k = 1:nPair
    c = colors(k,:);
    tE = Pairs(k).tExp;
    pe = Pairs(k).pe;

    m = isfinite(tE) & isfinite(pe) & (tE > 0);
    if nnz(m) < 2, continue; end

    semilogx(ax2, tE(m), pe(m), '-', ...
        'Color', c, 'LineWidth', 1, ...
        'DisplayName', Pairs(k).name);
end

xlabel(ax2, 't (s)', 'Interpreter','tex');
ylabel(ax2, 'Percent error (%)', 'Interpreter','tex');
title(ax2, 'Percent error on EXP timebase: 100 (Z_{pred}-Z_{exp}) / Z_{exp}', 'Interpreter','tex');
set(ax2,'XScale','log');
legend(ax2, 'Interpreter','none', 'Location','bestoutside');
ylim(ax2, [-50 50]);
%% ---------------- Export figures (PDF vector + PNG 600 dpi) ----------------
pdf1 = fullfile(outFolder, 'Overlay_Zth_ExpVsPred.pdf');
png1 = fullfile(outFolder, 'Overlay_Zth_ExpVsPred.png');
pdf2 = fullfile(outFolder, 'Overlay_PE_ExpVsPred.pdf');
png2 = fullfile(outFolder, 'Overlay_PE_ExpVsPred.png');

print(fig1, pdf1, '-dpdf', '-r600', '-painters');
exportgraphics(fig1, png1, 'Resolution', 600);

print(fig2, pdf2, '-dpdf', '-r600', '-painters');
exportgraphics(fig2, png2, 'Resolution', 600);

fprintf('Saved outputs to:\n  %s\n  %s\n  %s\n  %s\n', pdf1, png1, pdf2, png2);

end

%% =====================================================================
% Helpers
%% =====================================================================

function [t, z] = load_2col_numeric(path)
% load_2col_numeric
% Robustly parses a 2-column numeric file.
% - Ignores empty lines and comment lines starting with '#'
% - Accepts comma or whitespace delimiters
%
% Returns:
%   t: time [s] (t > 0 enforced)
%   z: Zth [K/W]

fid = fopen(path,'r');
if fid < 0
    error('Cannot open file: %s', path);
end

vals = zeros(0,2);
while true
    ln = fgetl(fid);
    if ~ischar(ln), break; end
    s = strtrim(ln);
    if isempty(s), continue; end
    if startsWith(s,'#'), continue; end

    % normalize commas to spaces
    s = strrep(s, ',', ' ');

    v = sscanf(s, '%f %f');
    if numel(v) >= 2
        vals(end+1,1) = v(1); %#ok<AGROW>
        vals(end,2)   = v(2);
    end
end
fclose(fid);

if size(vals,1) < 5
    error('File "%s" has too few numeric rows after parsing.', path);
end

t = vals(:,1);
z = vals(:,2);

m = isfinite(t) & isfinite(z) & (t > 0);
t = t(m);
z = z(m);

% sort + unique (keep last)
[t, ord] = sort(t);
z = z(ord);

[tU, ia] = unique(t, 'last');
zU = z(ia);

t = tU(:);
z = zU(:);

if numel(t) < 5
    error('File "%s" has too few valid points after cleaning.', path);
end
end

function rgb = hex2rgb(hex)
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

