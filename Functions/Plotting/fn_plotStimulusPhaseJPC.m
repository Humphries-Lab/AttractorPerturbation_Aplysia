function fn_plotStimulusPhaseJPC(ph, dyn, recording_ID, figuresDir) %#ok<INUSD>
% FN_PLOTSTIMULUSPHASEJPC  Publication-ready 2-panel figure for fn_stimulusPhaseJPC.
%   A  Population trajectory in the first jPCA plane, highlighting each stimulus cycle
%   B  Angle of the population state in the first jPCA plane at each stimulus
%
%   FN_PLOTSTIMULUSPHASEJPC(ph, dyn, recording_ID, figuresDir)

if ~isfield(ph, 'ok') || ~ph.ok || ~isfield(dyn, 'ok') || ~dyn.ok
    return;
end
if nargin < 4, figuresDir = ''; end

z    = ph.z;
nb   = size(z, 1);
sb   = dyn.startbin(:);
stim = ph.stim;
if isfield(ph, 'dt') && isfield(ph, 't0')
    dt = ph.dt; t0 = ph.t0;
else
    dt = median(diff(ph.t));
    t0 = ph.t(1) - 0.5 * dt;
end

deg   = char(176);
scale = prctile(sqrt(sum(z.^2, 2)), 99);
zn    = z / max(scale, eps);
lim   = 1.12 * max(abs(zn(:)));
pal   = [0 114 178; 213 94 0; 0 158 115; 204 121 167] / 255;   % Okabe-Ito
cols  = pal(mod((1:numel(stim)) - 1, 4) + 1, :);

fig = figure('Name', '06e Stimulus phase (jPCA plane)', 'Color', 'w', ...
    'Position', [80 80 1000 450], 'Visible', 'on');

% Panel A: Trajectory in the first jPCA plane
axA = axes(fig, 'Position', [0.08 0.15 0.39 0.74]); hold(axA, 'on');
plot(axA, zn(:,1), zn(:,2), '-', 'Color', [0.80 0.80 0.80], 'LineWidth', 0.75);
for k = 1:numel(stim)
    if isnan(stim(k).cycle), continue; end
    cc = stim(k).cycle;
    b1 = min(max(sb(cc), 1), nb); b2 = min(max(sb(cc+1), 1), nb);
    bs = min(max(floor((stim(k).t - t0) / dt) + 1, 1), nb);
    plot(axA, zn(b1:b2,1), zn(b1:b2,2), '-', 'Color', cols(k,:), 'LineWidth', 2.2);
    plot(axA, zn(bs,1), zn(bs,2), 'v', 'MarkerFaceColor', cols(k,:), ...
        'MarkerEdgeColor', 'k', 'MarkerSize', 10);
    pt = zn(bs, :);
    nr = norm(pt);
    if nr > 1e-6, u = pt / nr; else, u = [1, 0]; end
    lblPt = pt + 0.11 * lim * u;
    text(axA, lblPt(1), lblPt(2), stim(k).name, 'Color', cols(k,:), ...
        'FontWeight', 'bold', 'FontSize', 10.5, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Clipping', 'off');
end
axis(axA, 'equal'); xlim(axA, [-lim lim]); ylim(axA, [-lim lim]);
set(axA, 'XTick', [], 'YTick', [], 'Box', 'off', 'LineWidth', 1.1, 'FontSize', 10);
xlabel(axA, 'jPC1 (a.u.)'); ylabel(axA, 'jPC2 (a.u.)');

% Panel B: Angle of the population state in the plane at each stimulus
pax = polaraxes(fig, 'Position', [0.57 0.13 0.37 0.76]); hold(pax, 'on');
polarplot(pax, linspace(0, 2*pi, 200), ones(1, 200), '-', 'Color', [0.85 0.85 0.85], 'LineWidth', 1.0);

lbl_a = [stim.phase_abs_rad];
for k = 2:numel(stim)
    for j = 1:k-1
        da = angle(exp(1i * (lbl_a(k) - lbl_a(j))));
        if abs(da) < deg2rad(24)
            shift = deg2rad(12) * (2 * (da >= 0) - 1);
            lbl_a(k) = lbl_a(k) + shift;
            lbl_a(j) = lbl_a(j) - shift;
        end
    end
end

for k = 1:numel(stim)
    a = stim(k).phase_abs_rad;
    polarplot(pax, [a a], [0 1], '-', 'Color', cols(k,:), 'LineWidth', 2.4);
    polarplot(pax, a, 1, 'o', 'MarkerFaceColor', cols(k,:), 'MarkerEdgeColor', 'k', 'MarkerSize', 8.5);
    text(pax, lbl_a(k), 1.22, sprintf('%s  %.0f%s', stim(k).name, stim(k).phase_abs_deg, deg), ...
        'Color', cols(k,:), 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'FontSize', 10);
end
pax.RLim = [0 1.38]; pax.RTickLabel = {}; pax.RGrid = 'off';
pax.ThetaTick = 0:90:270; pax.FontSize = 10;

annotation(fig, 'textbox', [0.015 0.89 0.04 0.08], 'String', 'A', 'EdgeColor', 'none', ...
    'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'bold');
annotation(fig, 'textbox', [0.515 0.89 0.04 0.08], 'String', 'B', 'EdgeColor', 'none', ...
    'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'bold');

set(findall(fig, '-property', 'FontName'), 'FontName', 'Arial');
drawnow;

if ~isempty(figuresDir)
    if ~exist(figuresDir, 'dir'), mkdir(figuresDir); end
    out_png = fullfile(figuresDir, '06e_stimulus_phase_jpc.png');
    out_pdf = fullfile(figuresDir, '06e_stimulus_phase_jpc.pdf');
    if isfile(out_png), delete(out_png); end
    if isfile(out_pdf), delete(out_pdf); end
    try
        exportgraphics(fig, out_png, 'Resolution', 500);
        exportgraphics(fig, out_pdf, 'ContentType', 'vector');
    catch
        print(fig, out_png, '-dpng', '-r300');
    end
    fprintf('  Saved: %s (+ .pdf)\n', out_png);
end
end