function fn_plotDynamicalControls(dyn, surr, recording_ID, figuresDir) %#ok<INUSD>
% FN_PLOTDYNAMICALCONTROLS  Two clean control figures using plain, established terminology.
%
%   Figure 1 (06c1_stimulus_alignment.png / .pdf):
%     A  Single-cut test (no clustering): alignment within early/late halves minus between halves.
%     B  Causal timing of cluster switches: mean forward lag from protocol times to first post-landmark switch.
%
%   Figure 2 (06c2_surrogate_controls.png / .pdf):
%     Data (diamond) vs. circularly shifted surrogates (grey dots).
%     C  % variance in first jPCA plane (6 PCs)
%     D  Within- minus between-cluster alignment
%     E  PCs needed for 80% of variance

if ~isfield(dyn, 'ok') || ~dyn.ok, return; end
if nargin < 4, figuresDir = ''; end

blue = [0.00 0.45 0.70];
gry  = [0.55 0.55 0.55];
red  = [0.84 0.37 0.00];

%% ========================================================================
%  FIGURE 1 (06c1): Single-cut alignment test (A) & causal switch timing (B)
%  ========================================================================
fig1 = figure('Name', '06c1 Stimulus alignment', 'Color', 'w', ...
    'Position', [100 100 1120 450], 'Visible', 'on');

% Panel A: Early-vs-late split (no clusters)
axA = axes(fig1, 'Position', [0.08 0.16 0.38 0.72]); hold(axA, 'on');
bd = dyn.boundary;
if bd.ok
    plot(axA, bd.t, bd.contrast, '-', 'Color', blue, 'LineWidth', 1.6);
    plot(axA, bd.best_t, bd.best_contrast, 'o', 'MarkerFaceColor', blue, ...
        'MarkerEdgeColor', 'k', 'MarkerSize', 7);
    yl = ylim(axA);
    yl(2) = yl(2) + 0.16 * diff(yl);
    ylim(axA, yl);
    lm = dyn.landmarks;
    lmShort = strrep(lm.short, 'Per', 'C2');
    for k = 1:numel(lm.t)
        if lm.t(k) > dyn.t_range(1) && lm.t(k) < dyn.t_range(2)
            xline(axA, lm.t(k), '--', 'Color', red, 'LineWidth', 1.1);
            y_lbl = yl(2) - mod(k, 2) * 0.075 * diff(yl);
            text(axA, lm.t(k), y_lbl, lmShort{k}, 'Color', red, 'FontName', 'Arial', ...
                'FontSize', 8.5, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'Margin', 0.5);
        end
    end
    xlim(axA, dyn.t_range);
else
    text(axA, 0.5, 0.5, 'Too few cycles', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end
xlabel(axA, 'Cut time (s)');
ylabel(axA, 'Alignment: within halves - between halves');

% Panel B: Causal forward lag from protocol times to first post-landmark cluster switch
axB = axes(fig1, 'Position', [0.57 0.16 0.38 0.72]); hold(axB, 'on');
lt = dyn.landmark_test;
if lt.ok
    histogram(axB, lt.null, 30, 'FaceColor', gry, 'EdgeColor', 'w', 'Normalization', 'probability');
    xline(axB, lt.observed, '-', 'Color', red, 'LineWidth', 2.0);
    yl = ylim(axB);
    ylim(axB, [0, yl(2) * 1.18]);
    text(axB, 0.97, 0.93, sprintf('obs = +%.1f s, p = %.3f', lt.observed, lt.p), ...
        'Units', 'normalized', 'FontName', 'Arial', 'HorizontalAlignment', 'right', 'FontSize', 9.5);
else
    text(axB, 0.5, 0.5, 'No causal post-landmark switches', 'Units', 'normalized', 'HorizontalAlignment', 'center');
end
xlabel(axB, 'Mean forward lag to post-landmark switch (s)');
ylabel(axB, 'Proportion of permutations');

set(findall(fig1, '-property', 'FontName'), 'FontName', 'Arial');
set([axA axB], 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1.1, 'FontSize', 10);
addPanelLetters([axA axB], {'A', 'B'}, -0.15, 1.04);
exportDual(fig1, figuresDir, '06c1_stimulus_alignment');

%% ========================================================================
%  FIGURE 2 (06c2): Surrogate controls (Panels C, D, E)
%  ========================================================================
fig2 = figure('Name', '06c2 Surrogate controls', 'Color', 'w', ...
    'Position', [140 100 1140 440], 'Visible', 'on');

if isstruct(surr) && isfield(surr, 'real')
    axC = axes(fig2, 'Position', [0.08 0.16 0.23 0.72]);
    drawComparison(axC, 100 * surr.real.rot6, 100 * surr.rot6(:), ...
        '% variance in first jPCA plane (6 PCs)', surr.p.rot6, surr.n, blue, gry);

    axD = axes(fig2, 'Position', [0.41 0.16 0.23 0.72]);
    drawComparison(axD, surr.real.contrast, surr.contrast(:), ...
        'Within - between cluster alignment', surr.p.contrast, surr.n, blue, gry);

    axE = axes(fig2, 'Position', [0.74 0.16 0.23 0.72]);
    drawComparison(axE, surr.real.ndim80, surr.ndim80(:), ...
        'PCs for 80% of variance', surr.p.ndim80, surr.n, blue, gry);

    axes_all = [axC axD axE];
    letters  = {'C', 'D', 'E'};
else
    axC = axes(fig2, 'Position', [0.10 0.16 0.80 0.72]);
    text(axC, 0.5, 0.5, 'Surrogates not run', 'Units', 'normalized', 'HorizontalAlignment', 'center');
    axis(axC, 'off');
    axes_all = axC;
    letters  = {'C'};
end

set(findall(fig2, '-property', 'FontName'), 'FontName', 'Arial');
set(axes_all, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1.1, 'FontSize', 10, ...
    'XTickLabelRotation', 0);
addPanelLetters(axes_all, letters, -0.24, 1.04);
exportDual(fig2, figuresDir, '06c2_surrogate_controls');
end

function drawComparison(ax, realVal, surrVals, ylab, pval, nS, blue, gry)
hold(ax, 'on');
sv = surrVals(isfinite(surrVals));
rs = rng; rng(1);
plot(ax, 2 + 0.28 * (rand(numel(sv), 1) - 0.5), sv, 'o', ...
    'MarkerFaceColor', gry, 'MarkerEdgeColor', 'w', 'MarkerSize', 6.5);
rng(rs);
plot(ax, 1, realVal, 'd', 'MarkerFaceColor', blue, 'MarkerEdgeColor', 'k', 'MarkerSize', 9.5);
set(ax, 'XTick', [1 2], 'XTickLabel', {'Data', sprintf('Surr (n=%d)', nS)});
xlim(ax, [0.4 2.6]);
allv = [sv(:); realVal];
pad = 0.15 * max(max(allv) - min(allv), eps);
ylim(ax, [min(allv) - pad, max(allv) + 2.2 * pad]);
ylabel(ax, ylab);
if isfinite(pval)
    text(ax, 0.5, 0.97, sprintf('p = %.2f', pval), 'Units', 'normalized', ...
        'FontName', 'Arial', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top', 'FontSize', 9.5);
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
