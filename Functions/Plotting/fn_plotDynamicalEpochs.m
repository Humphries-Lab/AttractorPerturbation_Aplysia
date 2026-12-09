function fn_plotDynamicalEpochs(dyn, recording_ID, figuresDir) %#ok<INUSL>
% FN_PLOTDYNAMICALEPOCHS  Publication-ready 4-panel summary for fn_dynamicalEpochs.
%   A  Cycle-by-cycle subspace alignment
%   B  Cycle clusters over time with stimuli (P9, C2), straddling cycle, and 1st causal post-C2 switch
%   C  Cycles per cluster in each protocol epoch
%   D  Mean subspace alignment between protocol epochs

if ~isfield(dyn, 'ok') || ~dyn.ok
    fprintf('  Dynamical epochs: nothing to plot (%s)\n', dyn.message);
    return;
end
if nargin < 3, figuresDir = ''; end

nSeg = numel(dyn.segment_s);
nG   = dyn.nGroups;
nE   = numel(dyn.ep_labels);
bnd  = dyn.ep_bounds(2:end, 1);

% Colour-blind-safe cluster palette (Okabe-Ito extended)
baseCols = [0.00 0.45 0.70;
            0.84 0.37 0.00;
            0.00 0.62 0.45;
            0.80 0.47 0.65;
            0.90 0.62 0.00;
            0.34 0.71 0.91;
            0.45 0.45 0.45];
if nG <= size(baseCols, 1)
    cmap = baseCols(1:max(nG, 1), :);
else
    cmap = lines(nG);
end
colRed  = [0.84 0.37 0.00];
colGrey = [0.45 0.45 0.45];

fig = figure('Name', '06 Dynamical epochs', 'Color', 'w', ...
    'Position', [60 60 1280 820], 'Visible', 'on');
tlo = tiledlayout(fig, 2, 2, 'TileSpacing', 'loose', 'Padding', 'loose');

%% Panel A: Cycle-by-cycle subspace alignment
axA = nexttile(tlo, 1);
imagesc(axA, dyn.similarity);
caxis(axA, [0 1]);
colormap(axA, hot);
cbA = colorbar(axA);
cbA.Label.String = 'Subspace alignment';
cbA.Label.FontName = 'Arial';
cbA.Label.FontSize = 10;
cbA.TickDirection = 'out';
axis(axA, 'square');
hold(axA, 'on');
for k = 1:numel(bnd)
    idx = find(dyn.cycle_mid >= bnd(k), 1, 'first');
    if ~isempty(idx) && idx > 1
        xline(axA, idx - 0.5, 'w-', 'LineWidth', 1.1);
        yline(axA, idx - 0.5, 'w-', 'LineWidth', 1.1);
    end
end
xlabel(axA, 'Cycle');
ylabel(axA, 'Cycle');

%% Panel B: Cycle clusters on the time axis
axB = nexttile(tlo, 2); hold(axB, 'on');
stradCyc = [];
if isfield(dyn, 'c2_switch') && ~isempty(dyn.c2_switch.strad_cyc)
    stradCyc = dyn.c2_switch.strad_cyc;
end
for c = 1:nSeg
    t1 = dyn.cycle_t(c, 1); t2 = dyn.cycle_t(c, 2);
    if ismember(c, stradCyc)
        patch(axB, [t1 t2 t2 t1], [0 0 1 1], cmap(dyn.grps(c), :), ...
            'EdgeColor', 'k', 'LineStyle', '--', 'LineWidth', 1.4);
    else
        patch(axB, [t1 t2 t2 t1], [0 0 1 1], cmap(dyn.grps(c), :), ...
            'EdgeColor', 'w', 'LineWidth', 0.8);
    end
end
xl = dyn.t_range;
xlim(axB, xl);
ylim(axB, [0 1.28]);

stimT = dyn.landmarks.t(1); stimN = {'P9'};
iPer = find(strcmp(dyn.ep_labels, 'Perturbed'), 1);
if ~isempty(iPer)
    stimT(end+1) = dyn.ep_bounds(iPer, 1);
    stimN{end+1} = 'C2';
end

% Protocol epoch boundaries (dotted grey)
for k = 1:numel(bnd)
    if bnd(k) > xl(1) && bnd(k) < xl(2) && ~any(abs(stimT - bnd(k)) < 1e-9)
        plot(axB, [bnd(k) bnd(k)], [0 1.05], ':', 'Color', colGrey, 'LineWidth', 1.5);
    end
end
% Stimuli (solid vermilion, labels in top band)
for k = 1:numel(stimT)
    if stimT(k) > xl(1) && stimT(k) < xl(2)
        plot(axB, [stimT(k) stimT(k)], [0 1.16], '-', 'Color', colRed, 'LineWidth', 1.8);
        text(axB, stimT(k), 1.18, stimN{k}, 'Color', colRed, 'FontName', 'Arial', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'FontSize', 9.5, 'FontWeight', 'bold');
    end
end
% Protocol epoch labels (middle band, below P9/C2)
for e = 1:nE
    a = max(dyn.ep_bounds(e, 1), xl(1));
    b = min(dyn.ep_bounds(e, 2), xl(2));
    if b > a
        text(axB, (a + b) / 2, 1.04, dyn.ep_labels{e}, 'Color', [0.25 0.25 0.25], ...
            'FontName', 'Arial', 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', 'FontSize', 8.8);
    end
end

hL = gobjects(1, nG);
legTxt = arrayfun(@(g) sprintf('Cluster %d', g), 1:nG, 'UniformOutput', false);
for g = 1:nG
    hL(g) = patch(axB, NaN, NaN, cmap(g, :), 'EdgeColor', 'none');
end
if ~isempty(stradCyc)
    hL(end+1) = patch(axB, NaN, NaN, [0.92 0.92 0.92], ...
        'EdgeColor', 'k', 'LineStyle', '--', 'LineWidth', 1.3);
    legTxt{end+1} = 'Straddling C2 cycle';
end
if isfield(dyn, 'c2_switch') && ~isnan(dyn.c2_switch.first_causal_switch_t)
    tSw = dyn.c2_switch.first_causal_switch_t;
    if tSw >= xl(1) && tSw <= xl(2)
        hSw = plot(axB, tSw, 1.01, 'kv', 'MarkerFaceColor', 'k', 'MarkerSize', 6.5);
        hL(end+1) = hSw;
        legTxt{end+1} = sprintf('1st post-C2 switch (+%.0fs)', dyn.c2_switch.lag_s);
    end
end
legend(axB, hL, legTxt, 'Location', 'eastoutside', 'Box', 'off', 'FontSize', 8.8);
set(axB, 'YTick', []);
xlabel(axB, 'Time (s)');

%% Panel C: Cycles per cluster in each protocol epoch (auto text contrast)
axC = nexttile(tlo, 3);
M = dyn.cluster_by_epoch;
imagesc(axC, M);
colormap(axC, flipud(gray));
cmax = max(M(:));
if cmax > 0, caxis(axC, [0 cmax]); end
axis(axC, 'tight');
for g = 1:nG
    for e = 1:nE
        val = M(g, e);
        txtCol = 'k';
        if cmax > 0 && val > 0.45 * cmax
            txtCol = 'w';
        end
        text(axC, e, g, sprintf('%d', val), 'HorizontalAlignment', 'center', ...
            'Color', txtCol, 'FontName', 'Arial', 'FontWeight', 'bold', 'FontSize', 10.5);
    end
end
set(axC, 'XTick', 1:nE, 'XTickLabel', dyn.ep_labels, 'YTick', 1:nG, 'XTickLabelRotation', 0);
xlabel(axC, 'Protocol epoch');
ylabel(axC, 'Cluster');

%% Panel D: Mean alignment between protocol epochs (auto text contrast)
axD = nexttile(tlo, 4);
Esim = dyn.epoch_sim;
imagesc(axD, Esim);
caxis(axD, [0 1]);
colormap(axD, hot);
cbD = colorbar(axD);
cbD.Label.String = 'Mean alignment';
cbD.Label.FontName = 'Arial';
cbD.Label.FontSize = 10;
cbD.TickDirection = 'out';
axis(axD, 'square');
for a = 1:nE
    for b = 1:nE
        val = Esim(a, b);
        if ~isnan(val)
            txtCol = 'w';
            if val >= 0.65
                txtCol = 'k';
            end
            text(axD, b, a, sprintf('%.2f', val), 'HorizontalAlignment', 'center', ...
                'Color', txtCol, 'FontName', 'Arial', 'FontWeight', 'bold', 'FontSize', 10);
        end
    end
end
set(axD, 'XTick', 1:nE, 'XTickLabel', dyn.ep_labels, ...
    'YTick', 1:nE, 'YTickLabel', dyn.ep_labels, 'XTickLabelRotation', 0);

%% Global styling, panel letters & export
set(findall(fig, '-property', 'FontName'), 'FontName', 'Arial');
set([axA axB axC axD], 'TickDir', 'out', 'LineWidth', 1.1, 'FontSize', 10);
set([axA axC axD], 'Box', 'on');
set(axB, 'Box', 'off');

addPanelLetters([axA axB axC axD], {'A', 'B', 'C', 'D'}, -0.14, 1.04);
exportDual(fig, figuresDir, '06_dynamical_epochs');
end

function addPanelLetters(axList, letters, xOff, yOff)
for k = 1:numel(axList)
    text(axList(k), xOff, yOff, letters{k}, 'Units', 'normalized', ...
        'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'bold', ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', ...
        'Clipping', 'off');
end
end

function exportDual(fig, figuresDir, baseName)
if ~isempty(figuresDir)
    if ~exist(figuresDir, 'dir'), mkdir(figuresDir); end
    out_png = fullfile(figuresDir, [baseName '.png']);
    out_pdf = fullfile(figuresDir, [baseName '.pdf']);
    if isfile(out_png), delete(out_png); end
    if isfile(out_pdf), delete(out_pdf); end
    exportgraphics(fig, out_png, 'Resolution', 500);
    try
        exportgraphics(fig, out_pdf, 'ContentType', 'vector');
    catch
    end
    fprintf('  Saved: %s (+ .pdf)\n', out_png);
end
drawnow;
end 
