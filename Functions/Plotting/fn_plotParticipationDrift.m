function fn_plotParticipationDrift(part, dyn, recording_ID, figuresDir) %#ok<INUSD>
% FN_PLOTPARTICIPATIONDRIFT  Two clean, single-question figures for Section 6e.
%
%   Figure 1 (06e1_participation_drift.png / .pdf):
%     A  Per-cycle neuron participation heatmap (normalised to max-activity cycle)
%     B  Directional drift: participation cosine similarity vs. time between cycles
%
%   Figure 2 (06e2_participation_latent_coupling.png / .pdf):
%     C  Participation cosine distance vs. latent subspace movement
%     D  Fraction of step-to-step population rate change (Delta p_c) in the Evoked K-D subspace
%
%   FN_PLOTPARTICIPATIONDRIFT(part, dyn, recording_ID, figuresDir)

if ~isfield(part, 'ok') || ~part.ok || ~isfield(dyn, 'ok') || ~dyn.ok
    return;
end
if nargin < 4, figuresDir = ''; end

[nN, nCyc] = size(part.P_norm);

% Colour-blind-safe palette (Okabe-Ito)
colBlue = [0.00 0.45 0.70];
colRed  = [0.84 0.37 0.00];
colTeal = [0.00 0.62 0.45];
colGrey = [0.78 0.78 0.78];
colDark = [0.35 0.35 0.35];
other   = ~part.is_same_ep & ~part.is_ER;

%% ========================================================================
%  FIGURE 1 (06e1): Participation across cycles & directional drift (A, B)
%  ========================================================================
fig1 = figure('Name', '06e1 Participation drift', 'Color', 'w', ...
    'Position', [80 120 1120 440], 'Visible', 'on');

% Panel A: Heatmap
ax1A = axes(fig1, 'Position', [0.07 0.16 0.37 0.72]);
com = (part.P_norm * (1:nCyc)') ./ max(sum(part.P_norm, 2), eps);
[~, sort_n] = sort(com, 'ascend');
imagesc(ax1A, 1:nCyc, 1:nN, part.P_norm(sort_n, :));
colormap(ax1A, parula);
caxis(ax1A, [0 1]);
cb = colorbar(ax1A);
cb.Label.String = 'Normalised participation';
cb.Label.FontName = 'Arial';
cb.Label.FontSize = 10;
cb.TickDirection = 'out';
hold(ax1A, 'on');

for k = 1:numel(part.stim_t)
    c_st = interp1(dyn.cycle_mid, 1:nCyc, part.stim_t(k), 'linear', 'extrap');
    if c_st >= 1 && c_st <= nCyc
        xline(ax1A, c_st, '-',  'Color', [0 0 0 0.50], 'LineWidth', 2.2);
        xline(ax1A, c_st, '--', 'Color', 'w',          'LineWidth', 1.2);
        text(ax1A, c_st, -0.02 * nN, part.stim_names{k}, ...
            'Color', colRed, 'FontName', 'Arial', 'FontWeight', 'bold', ...
            'FontSize', 9.5, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'bottom', 'Clipping', 'off');
    end
end
xlim(ax1A, [0.5, nCyc + 0.5]);
ylim(ax1A, [0.5, nN + 0.5]);
xlabel(ax1A, 'Cycle');
ylabel(ax1A, 'Neurons (sorted by max-activity cycle)');

% Panel B: Directional drift
ax1B = axes(fig1, 'Position', [0.58 0.16 0.38 0.72]);
hold(ax1B, 'on');
scatter(ax1B, part.lag_s(other), part.psim_pairs(other), 18, colGrey, 'filled', ...
    'MarkerFaceAlpha', 0.65, 'DisplayName', 'Other pairs');
scatter(ax1B, part.lag_s(part.is_same_ep), part.psim_pairs(part.is_same_ep), 26, colBlue, 'filled', ...
    'MarkerFaceAlpha', 0.85, 'DisplayName', 'Same epoch');
if any(part.is_ER)
    scatter(ax1B, part.lag_s(part.is_ER), part.psim_pairs(part.is_ER), 28, colRed, 'filled', ...
        'MarkerFaceAlpha', 0.85, 'DisplayName', 'Evoked–Recovery');
end
if part.drift.ok
    t_split = max(part.lag_s(part.is_same_ep));
    t_max   = max(part.lag_s);
    t_in    = linspace(0, t_split, 50);
    t_ext   = linspace(t_split, t_max, 50);
    slope_s = part.drift.slope_per_min / 60;
    plot(ax1B, t_in,  polyval([slope_s, part.drift.intercept], t_in),  '-k',  'LineWidth', 1.8, ...
        'DisplayName', 'Within-epoch fit');
    plot(ax1B, t_ext, polyval([slope_s, part.drift.intercept], t_ext), '--k', 'LineWidth', 1.5, ...
        'DisplayName', 'Extrapolated');
    stat1B = sprintf('\\rho = %.2f (%s)\nE–R: %.2f obs, %.2f pred', ...
        part.rho_lag, fmtP(part.p_lag), part.drift.obs_ER, part.drift.pred_ER);
else
    stat1B = sprintf('\\rho = %.2f (%s)', part.rho_lag, fmtP(part.p_lag));
end
ylim(ax1B, [0, 1.05]);
yticks(ax1B, 0:0.2:1.0);
xlabel(ax1B, 'Time between cycles (s)');
ylabel(ax1B, 'Participation cosine similarity');
text(ax1B, 0.98, 0.98, stat1B, 'Units', 'normalized', 'FontName', 'Arial', ...
    'FontSize', 9, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
legend(ax1B, 'Location', 'southwest', 'Box', 'off', 'FontSize', 8.8);

styleAxes(fig1, ax1A, ax1B);
addPanelLetters([ax1A ax1B], {'A', 'B'}, -0.15, 1.04);
exportDual(fig1, figuresDir, '06e1_participation_drift');

%% ========================================================================
%  FIGURE 2 (06e2): Coupling to latent shift & Evoked subspace projection (C, D)
%  ========================================================================
fig2 = figure('Name', '06e2 Participation latent coupling', 'Color', 'w', ...
    'Position', [120 120 1120 440], 'Visible', 'on');

% Panel C: Turnover vs. latent subspace movement
ax2A = axes(fig2, 'Position', [0.08 0.16 0.38 0.72]);
hold(ax2A, 'on');
scatter(ax2A, 1 - part.psim_pairs(other), 1 - part.lsim_pairs(other), 18, colGrey, 'filled', ...
    'MarkerFaceAlpha', 0.65, 'DisplayName', 'Other pairs');
scatter(ax2A, 1 - part.psim_pairs(part.is_same_ep), 1 - part.lsim_pairs(part.is_same_ep), 26, colBlue, 'filled', ...
    'MarkerFaceAlpha', 0.85, 'DisplayName', 'Same epoch');
if any(part.is_ER)
    scatter(ax2A, 1 - part.psim_pairs(part.is_ER), 1 - part.lsim_pairs(part.is_ER), 28, colRed, 'filled', ...
        'MarkerFaceAlpha', 0.85, 'DisplayName', 'Evoked–Recovery');
end
xmax_a = max(1 - part.psim_pairs, [], 'omitnan');
if isfinite(xmax_a) && xmax_a > 0
    xlim(ax2A, [0, ceil(xmax_a * 10) / 10]);
end
ylim(ax2A, [0, 1.02]);
yticks(ax2A, 0:0.2:1.0);
xlabel(ax2A, 'Participation cosine distance (1 - cos sim)');
ylabel(ax2A, 'Latent subspace movement');
text(ax2A, 0.04, 0.96, sprintf('r = %.2f (%s)', part.r_couple, fmtP(part.p_couple)), ...
    'Units', 'normalized', 'FontName', 'Arial', 'FontSize', 9.5, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
legend(ax2A, 'Location', 'southeast', 'Box', 'off', 'FontSize', 8.8);

% Panel D: Fraction of step-to-step change inside the Evoked K-D subspace
ax2B = axes(fig2, 'Position', [0.58 0.16 0.38 0.72]);
hold(ax2B, 'on');
yline(ax2B, part.chance_potent, ':', 'Color', colDark, 'LineWidth', 1.4);
plot(ax2B, dyn.cycle_mid, part.potent_frac, '-o', 'Color', colTeal, ...
    'MarkerFaceColor', colTeal, 'MarkerEdgeColor', 'w', 'LineWidth', 1.8, 'MarkerSize', 6);
for k = 1:numel(part.stim_t)
    plot(ax2B, [part.stim_t(k), part.stim_t(k)], [0, 1.02], '--', 'Color', colRed, ...
        'LineWidth', 1.2);
    text(ax2B, part.stim_t(k), 1.03, part.stim_names{k}, 'Color', colRed, ...
        'FontName', 'Arial', 'FontWeight', 'bold', 'FontSize', 9.5, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
end
xlim(ax2B, dyn.t_range);
ylim(ax2B, [0, 1.05]);
yticks(ax2B, 0:0.2:1.0);
xlabel(ax2B, 'Time (s)');
ylabel(ax2B, sprintf('Fraction of \\Delta p_c in Evoked %dD subspace', part.K_potent));
text(ax2B, dyn.t_range(2) * 0.98, part.chance_potent + 0.025, ...
    sprintf('Chance (%.2f)', part.chance_potent), 'Color', colDark, ...
    'FontName', 'Arial', 'FontSize', 8.8, 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom');

styleAxes(fig2, ax2A, ax2B);
addPanelLetters([ax2A ax2B], {'C', 'D'}, -0.15, 1.04);
exportDual(fig2, figuresDir, '06e2_participation_latent_coupling');
end

function styleAxes(fig, axLeft, axRight)
set(findall(fig, '-property', 'FontName'), 'FontName', 'Arial');
set([axLeft axRight], 'TickDir', 'out', 'LineWidth', 1.1, 'FontSize', 10);
set(axRight, 'Box', 'off');
if ~isempty(findobj(axLeft, 'Type', 'image'))
    set(axLeft, 'Box', 'on');
else
    set(axLeft, 'Box', 'off');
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

function s = fmtP(p)
if isnan(p)
    s = 'p = NaN';
elseif p < 0.001
    s = 'p < 0.001';
elseif p < 0.01
    s = sprintf('p = %.3f', p);
else
    s = sprintf('p = %.2f', p);
end
end
