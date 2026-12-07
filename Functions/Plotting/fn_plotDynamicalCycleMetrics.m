function fn_plotDynamicalCycleMetrics(cyc, dyn, recording_ID, figuresDir) %#ok<INUSL>
% FN_PLOTDYNAMICALCYCLEMETRICS  Per-cycle dimensionality, subspace alignment, and stimulus phase.
%   A  Participation ratio (PR / N) per cycle
%   B  Subspace alignment with the previous cycle and with the first Evoked cycle
%   C  Fraction of the cycle elapsed at each stimulus

if ~isfield(cyc, 'ok') || ~cyc.ok, return; end
if nargin < 4, figuresDir = ''; end

colRed  = [0.84 0.37 0.00];
colBlue = [0.00 0.45 0.70];
colGrey = [0.50 0.50 0.50];

t  = cyc.cycle_mid;
nS = numel(cyc.stim);
xl = [cyc.cycle_t(1, 1), cyc.cycle_t(end, 2)];

fig = figure('Name', '06d Cycle metrics', 'Position', [100 60 820 820], ...
    'Visible', 'on', 'Color', 'w');
tl = tiledlayout(fig, 5, 1, 'TileSpacing', 'compact', 'Padding', 'loose');

%% Panel A: PR / N per cycle
axA = nexttile(tl, [2 1]); hold(axA, 'on');
plot(axA, t, cyc.PR_norm, '-o', 'Color', colRed, 'MarkerFaceColor', colRed, ...
    'MarkerEdgeColor', 'w', 'MarkerSize', 5.5, 'LineWidth', 1.6);
ylabel(axA, 'PR / N');
xlim(axA, xl);
ylA = ylim(axA);
ylim(axA, [max(0, ylA(1) - 0.05 * diff(ylA)), ylA(2) + 0.08 * diff(ylA)]);
set(axA, 'XTickLabel', []);
drawStimLines(axA, cyc.stim, colRed, true);

%% Panel B: Subspace alignment per cycle
axB = nexttile(tl, [2 1]); hold(axB, 'on');
hR = plot(axB, t, cyc.align_ref,  '-s', 'Color', colGrey, 'MarkerFaceColor', colGrey, ...
    'MarkerEdgeColor', 'w', 'MarkerSize', 5.5, 'LineWidth', 1.5);
hP = plot(axB, t, cyc.align_prev, '-o', 'Color', colBlue, 'MarkerFaceColor', colBlue, ...
    'MarkerEdgeColor', 'w', 'MarkerSize', 5.5, 'LineWidth', 1.6);
hT = plot(axB, t(cyc.ref_cycle), 0.03, '^', 'MarkerSize', 7.5, ...
    'MarkerFaceColor', 'w', 'MarkerEdgeColor', colGrey, 'LineWidth', 1.4);
for k = 1:nS
    plot(axB, [cyc.stim(k).t, cyc.stim(k).t], [0, 1.02], '--', 'Color', colRed, ...
        'LineWidth', 1.2, 'HandleVisibility', 'off');
end
ylabel(axB, 'Subspace alignment');
xlabel(axB, 'Time (s)');
xlim(axB, xl);
ylim(axB, [0 1.24]);
yticks(axB, 0:0.2:1.0);
lg = legend(axB, [hP hR hT], ...
    {'With previous cycle', 'With first Evoked cycle', 'First Evoked cycle'}, ...
    'Location', 'north', 'NumColumns', 3, 'Box', 'off', 'FontSize', 8.8);
lg.ItemTokenSize = [16, 12];

%% Panel C: Stimulus phase within its cycle
axC = nexttile(tl); hold(axC, 'on');
for k = 1:nS
    s = cyc.stim(k);
    plot(axC, [0 1], [k k], '-', 'Color', [0.82 0.82 0.82], 'LineWidth', 6);
    if ~isnan(s.phase_frac)
        plot(axC, s.phase_frac, k, 'v', 'MarkerSize', 9, ...
            'MarkerFaceColor', colRed, 'MarkerEdgeColor', 'k', 'LineWidth', 0.9);
        text(axC, s.phase_frac, k - 0.36, sprintf('Cycle %d', s.cycle), ...
            'HorizontalAlignment', 'center', 'FontName', 'Arial', 'FontSize', 9);
    end
end
set(axC, 'YTick', 1:nS, 'YTickLabel', {cyc.stim.name}, 'YDir', 'reverse', 'XTick', 0:0.25:1);
xlim(axC, [0 1]);
ylim(axC, [0.2, nS + 0.55]);
xlabel(axC, 'Phase within cycle (fraction elapsed)');

%% Global styling, panel letters & export
set(findall(fig, '-property', 'FontName'), 'FontName', 'Arial');
set([axA axB axC], 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1.1, 'FontSize', 10);

addPanelLetters([axA axB axC], {'A', 'B', 'C'}, -0.10, 1.03);
exportDual(fig, figuresDir, '06d_dynamical_cycle_metrics');
end

function drawStimLines(ax, stim, colRed, showLabels)
yl = ylim(ax);
for k = 1:numel(stim)
    plot(ax, [stim(k).t, stim(k).t], yl, '--', 'Color', colRed, ...
        'LineWidth', 1.2, 'HandleVisibility', 'off');
    if showLabels
        text(ax, stim(k).t, yl(2) + 0.02 * diff(yl), stim(k).name, ...
            'Color', colRed, 'FontName', 'Arial', 'FontWeight', 'bold', ...
            'FontSize', 9.5, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', 'Clipping', 'off');
    end
end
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