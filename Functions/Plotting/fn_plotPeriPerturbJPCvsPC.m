function fn_plotPeriPerturbJPCvsPC(spike_conv, fs, dyn, cfg, varargin)
% FN_PLOTPERIPERTURBJPCVSPC  Publication-ready peri-C2 trajectory check (06a2_periC2_jPCvsPC).
%
%   Compares the exact same peri-C2 window (last 2 complete pre-C2 cycles through
%   first 2 complete post-C2 cycles) in:
%     A  First jPCA plane (jPC1 vs jPC2)
%     B  First PC plane (PC1 vs PC2)
%     C  Trajectory deviation from pre-C2 centroid: Full 6D vs PC1-2 vs jPC1-2

if ~isfield(dyn, 'ok') || ~dyn.ok, return; end

% Support both (..., recording_ID, figuresDir) and (..., savePath)
figuresDir = '';
baseName   = '06a2_periC2_jPCvsPC';
if numel(varargin) >= 2
    figuresDir = varargin{2};
elseif numel(varargin) == 1 && ~isempty(varargin{1})
    [figuresDir, baseName] = fileparts(varargin{1});
end

% Resolve C2 timestamp from dyn.c2_switch (or fallback to Perturbed epoch start)
t_C2 = NaN;
if isfield(dyn, 'c2_switch') && isfield(dyn.c2_switch, 't_C2')
    t_C2 = dyn.c2_switch.t_C2;
else
    iP = find(strcmp(dyn.ep_labels, 'Perturbed'), 1);
    if ~isempty(iP), t_C2 = dyn.ep_bounds(iP, 1); end
end
if isnan(t_C2)
    fprintf('  Peri-C2 jPCA vs PC plot: skipped (no C2 landmark).\n');
    return;
end

if exist('jPCA', 'file') ~= 2 && isfield(cfg, 'DYN_CODE_DIR') && isfolder(cfg.DYN_CODE_DIR)
    addpath(genpath(cfg.DYN_CODE_DIR), '-end');
end

%% 1. Bin spike_conv identically to fn_dynamicalEpochs
[nN, nFrames] = size(spike_conv);
bf      = max(round(fs * cfg.DYN_BIN_MS / 1000), 1);
bin_eff = 1000 * bf / fs;
f1      = max(round(dyn.t_range(1) * fs) + 1, 1);
f2      = min(round(dyn.t_range(2) * fs), nFrames);
nb      = floor((f2 - f1 + 1) / bf);
t0      = (f1 - 1) / fs;

X = zeros(nb, nN);
for b0 = 1:500:nb
    b1  = min(b0 + 499, nb);
    seg = double(spike_conv(:, f1 + (b0-1)*bf : f1 + b1*bf - 1));
    X(b0:b1, :) = reshape(mean(reshape(seg, nN, bf, b1-b0+1), 2), nN, b1-b0+1)';
end
t_b = (t0 + ((0:nb-1) + 0.5) * (bin_eff / 1000))';   % nb x 1 bin center times (s)

%% 2. Select peri-C2 cycles: last 2 complete pre-C2, straddling (if any), first 2 complete post-C2
seg_s     = dyn.cycle_t;
pre_idx   = find(seg_s(:, 2) <= t_C2);
strad_idx = find(seg_s(:, 1) <  t_C2 & seg_s(:, 2) > t_C2);
post_idx  = find(seg_s(:, 1) >= t_C2);

if isempty(pre_idx) || isempty(post_idx)
    fprintf('  Peri-C2 jPCA vs PC plot: skipped (need >=1 complete cycle before and after C2).\n');
    return;
end

sel_pre  = pre_idx(max(1, end-1):end);
sel_post = post_idx(1:min(2, numel(post_idx)));
sel_all  = unique([sel_pre(:); strad_idx(:); sel_post(:)], 'sorted');

t_win  = [seg_s(sel_all(1), 1), seg_s(sel_all(end), 2)];
in_win = (t_b >= t_win(1)) & (t_b <= t_win(2));
t_w    = t_b(in_win);
if nnz(in_win) < 6
    fprintf('  Peri-C2 jPCA vs PC plot: skipped (too few bins in peri-C2 window).\n');
    return;
end

%% 3. Compute PC space (top 6 PCs) and fixed 6-PC jPCA space on the same X
ws = warning('off', 'stats:pca:ColRankDefX');
c_w = onCleanup(@() warning(ws));

[~, score_pc] = pca(X);
n6    = min(6, size(score_pc, 2));
pc6_w = score_pc(in_win, 1:n6);
pc2_w = pc6_w(:, 1:2);

try
    p6.params = false; p6.numPCs = n6; p6.suppressBWrosettes = true;
    p6.suppressHistograms = true; p6.suppressText = true;
    t_j = (1:nb) * 50;
    D6(1).A = X; D6(1).times = t_j';
    [Proj6, Summ6] = jPCA(D6, t_j, p6);

    if isfield(Proj6, 'projAllTimes') && size(Proj6(1).projAllTimes, 1) == nb
        jpc6_w = Proj6(1).projAllTimes(in_win, 1:min(n6, size(Proj6(1).projAllTimes, 2)));
    elseif isfield(Summ6, 'jPCs_highD') && size(Summ6.jPCs_highD, 1) == nN
        Xc = X - mean(X, 1);
        jpc6_all = Xc * Summ6.jPCs_highD(:, 1:min(n6, size(Summ6.jPCs_highD, 2)));
        jpc6_w   = jpc6_all(in_win, :);
    elseif size(Proj6(1).proj, 1) == nb
        jpc6_w = Proj6(1).proj(in_win, 1:min(n6, size(Proj6(1).proj, 2)));
    else
        b_idx  = round(Proj6(1).times(:) / 50);
        valid  = b_idx >= 1 & b_idx <= nb;
        jpc6_w = interp1(t_b(b_idx(valid)), ...
            Proj6(1).proj(valid, 1:min(n6, size(Proj6(1).proj, 2))), t_w, 'linear', 'extrap');
    end
    jpc2_w = jpc6_w(:, 1:2);
catch ME
    loc = '';
    if ~isempty(ME.stack), loc = sprintf(' (%s:%d)', ME.stack(1).name, ME.stack(1).line); end
    warning('fn_plotPeriPerturbJPCvsPC:jPCAFailed', 'jPCA projection failed%s: %s', loc, ME.message);
    return;
end

% Compute each 2D plane's variance share within its own 6D space (avoids jPCA soft-norm mismatch)
var6_pc  = max(sum(var(pc6_w,  0, 1)), eps);
var6_jpc = max(sum(var(jpc6_w, 0, 1)), eps);
v_pc2_w  = 100 * sum(var(pc2_w,  0, 1)) / var6_pc;
v_jpc2_w = 100 * sum(var(jpc2_w, 0, 1)) / var6_jpc;

%% 4. Deviation from pre-C2 centroid (jPC1-2 vs PC1-2 vs full 6D)
pre_mask_w = (t_w < t_C2);
if nnz(pre_mask_w) < 3
    pre_mask_w = (t_w >= seg_s(sel_pre(1), 1)) & (t_w <= seg_s(sel_pre(end), 2));
end

dev_jpc2 = sqrt(sum((jpc2_w - mean(jpc2_w(pre_mask_w, :), 1)).^2, 2));
dev_pc2  = sqrt(sum((pc2_w  - mean(pc2_w(pre_mask_w,  :), 1)).^2, 2));
dev_pc6  = sqrt(sum((pc6_w  - mean(pc6_w(pre_mask_w,  :), 1)).^2, 2));

dev_jpc2_n = dev_jpc2 / max(std(dev_jpc2(pre_mask_w)), eps);
dev_pc2_n  = dev_pc2  / max(std(dev_pc2(pre_mask_w)),  eps);
dev_pc6_n  = dev_pc6  / max(std(dev_pc6(pre_mask_w)),  eps);

post_mask_w = (t_w >= t_C2);
fprintf('  Peri-C2 window (%.0f-%.0f s): jPC1-2 %.1f%% vs PC1-2 %.1f%% of 6D var | peak post-C2 dev: 6D=%.1f, PC1-2=%.1f, jPC1-2=%.1f SD\n', ...
    t_win(1), t_win(2), v_jpc2_w, v_pc2_w, ...
    max(dev_pc6_n(post_mask_w)), max(dev_pc2_n(post_mask_w)), max(dev_jpc2_n(post_mask_w)));

%% 5. Publication-ready layout (matched to 06c1 / 06c2 / 06e1 / 06e2)
[~, iC2] = min(abs(t_w - t_C2));
fig = figure('Name', '06a2 Peri-C2 jPCA vs PC', 'Color', 'w', ...
    'Position', [80 120 1260 440], 'Visible', 'on');

% Okabe-Ito palette (vermilion reserved strictly for C2 across all panels)
colBlueLight   = [0.42 0.72 0.90];
colBlue        = [0.00 0.45 0.70];
colAmber       = [0.90 0.62 0.00];
colPurpleLight = [0.80 0.47 0.65];
colPurpleDark  = [0.55 0.20 0.45];
colRed         = [0.84 0.37 0.00];   % C2 stimulus colour (matches all Section 6 plots)
colTeal        = [0.00 0.62 0.45];
colCharcoal    = [0.15 0.15 0.15];

cPre  = [colBlueLight; colBlue];
cPost = [colPurpleLight; colPurpleDark];

axA = axes(fig, 'Position', [0.07 0.23 0.24 0.65]);
axB = axes(fig, 'Position', [0.38 0.23 0.24 0.65]);
axC = axes(fig, 'Position', [0.70 0.23 0.25 0.65]);

% Panel A: jPCA plane
plotTrajClean(axA, jpc2_w, t_w, seg_s, sel_pre, strad_idx, sel_post, iC2, ...
    cPre, colAmber, cPost, colRed, 'jPC 1', 'jPC 2', sprintf('%.0f%% of 6D var', v_jpc2_w));

% Panel B: PC plane
plotTrajClean(axB, pc2_w, t_w, seg_s, sel_pre, strad_idx, sel_post, iC2, ...
    cPre, colAmber, cPost, colRed, 'PC 1', 'PC 2', sprintf('%.0f%% of 6D var', v_pc2_w));

% Shared legend centered along the bottom
hold(axA, 'on');
hPre  = plot(axA, NaN, NaN, '-', 'Color', colBlue,       'LineWidth', 2.0);
hPost = plot(axA, NaN, NaN, '-', 'Color', colPurpleDark, 'LineWidth', 2.0);
hC2   = plot(axA, NaN, NaN, 'd', 'MarkerFaceColor', colRed, ...
    'MarkerEdgeColor', 'w', 'LineWidth', 1.1, 'MarkerSize', 7.5);
if ~isempty(strad_idx)
    hStr = plot(axA, NaN, NaN, '-', 'Color', colAmber, 'LineWidth', 2.0);
    lgdH = [hPre, hStr, hPost, hC2];
    lgdL = {'Pre-C2 cycles', 'C2 cycle', 'Post-C2 cycles', 'C2 onset'};
else
    lgdH = [hPre, hPost, hC2];
    lgdL = {'Pre-C2 cycles', 'Post-C2 cycles', 'C2 onset'};
end
lgdAB = legend(axA, lgdH, lgdL, 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 9.2);
set(lgdAB, 'Units', 'normalized', 'Position', [0.22 0.02 0.56 0.06]);

% Panel C: Trajectory deviation from pre-C2 centroid
hold(axC, 'on');
t_rel = t_w - t_C2;
plot(axC, t_rel, dev_pc6_n,  '-',  'Color', colCharcoal, 'LineWidth', 1.8, 'DisplayName', 'Full 6D');
plot(axC, t_rel, dev_pc2_n,  '-',  'Color', colBlue,     'LineWidth', 1.5, 'DisplayName', 'PC 1–2');
plot(axC, t_rel, dev_jpc2_n, '--', 'Color', colTeal,     'LineWidth', 1.5, 'DisplayName', 'jPC 1–2');

dt_pad = 0.04 * (t_rel(end) - t_rel(1));
xlim(axC, [t_rel(1) - 0.01 * (t_rel(end) - t_rel(1)), t_rel(end) + dt_pad]);
yl = ylim(axC);
yTop = max(yl(2) * 1.12, 1);
ylim(axC, [0, yTop]);
plot(axC, [0 0], [0, yTop], '--', 'Color', colRed, 'LineWidth', 1.2, 'HandleVisibility', 'off');
text(axC, 0, yTop * 1.01, 'C2', 'Color', colRed, 'FontName', 'Arial', ...
    'FontWeight', 'bold', 'FontSize', 9.5, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', 'Clipping', 'off');

xlabel(axC, 'Time from C2 (s)');
ylabel(axC, 'Deviation from pre-C2 (SD)');
legend(axC, 'Location', 'northwest', 'Box', 'off', 'FontSize', 8.8);

% Global styling matching 06c1 / 06c2 / 06e1 / 06e2
set(findall(fig, '-property', 'FontName'), 'FontName', 'Arial');
set([axA axB axC], 'Box', 'off', 'TickDir', 'out', 'LineWidth', 1.1, 'FontSize', 10);
addPanelLetters([axA axB axC], {'A', 'B', 'C'}, -0.20, 1.05);
exportDual(fig, figuresDir, baseName);
end

function plotTrajClean(ax, XY, t_w, seg_s, sel_pre, strad_idx, sel_post, iC2, ...
    cPre, cStrad, cPost, colC2, xl, yl, statTxt)
hold(ax, 'on');
plot(ax, XY(:,1), XY(:,2), '-', 'Color', [0.88 0.88 0.88], 'LineWidth', 0.9);

span = max([max(XY(:,1)) - min(XY(:,1)), max(XY(:,2)) - min(XY(:,2)), eps]);

for k = 1:numel(sel_pre)
    cIdx = sel_pre(k);
    m = (t_w >= seg_s(cIdx,1)) & (t_w <= seg_s(cIdx,2));
    col = cPre(min(k, size(cPre,1)), :);
    plot(ax, XY(m,1), XY(m,2), '-', 'Color', col, 'LineWidth', 1.7);
    addArrowHead(ax, XY(m,:), col, span);
end
for k = 1:numel(strad_idx)
    cIdx = strad_idx(k);
    m = (t_w >= seg_s(cIdx,1)) & (t_w <= seg_s(cIdx,2));
    plot(ax, XY(m,1), XY(m,2), '-', 'Color', cStrad, 'LineWidth', 1.9);
    addArrowHead(ax, XY(m,:), cStrad, span);
end
for k = 1:numel(sel_post)
    cIdx = sel_post(k);
    m = (t_w >= seg_s(cIdx,1)) & (t_w <= seg_s(cIdx,2));
    col = cPost(min(k, size(cPost,1)), :);
    plot(ax, XY(m,1), XY(m,2), '-', 'Color', col, 'LineWidth', 1.7);
    addArrowHead(ax, XY(m,:), col, span);
end

% C2 onset marker in the same vermilion used across Section 6 + bold C2 label
plot(ax, XY(iC2,1), XY(iC2,2), 'd', 'MarkerFaceColor', colC2, ...
    'MarkerEdgeColor', 'w', 'LineWidth', 1.2, 'MarkerSize', 8.5);
text(ax, XY(iC2,1) + 0.045 * span, XY(iC2,2), 'C2', 'Color', colC2, ...
    'FontName', 'Arial', 'FontWeight', 'bold', 'FontSize', 9.2, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');

axis(ax, 'equal');
xl0 = xlim(ax); yl0 = ylim(ax);
dx = 0.09 * diff(xl0); dy = 0.09 * diff(yl0);
xlim(ax, [xl0(1) - dx, xl0(2) + dx]);
ylim(ax, [yl0(1) - dy, yl0(2) + dy]);

xlabel(ax, xl);
ylabel(ax, yl);
text(ax, 0.98, 0.98, statTxt, 'Units', 'normalized', 'FontName', 'Arial', ...
    'FontSize', 9, 'Color', [0.25 0.25 0.25], ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
end

function addArrowHead(ax, pts, col, span)
n = size(pts, 1);
if n < 10, return; end
idx = round(0.5 * n);
i1 = max(1, idx - 2);
i2 = min(n, idx + 2);
v = pts(i2, :) - pts(i1, :);
nv = norm(v);
if nv < eps, return; end
u = v / nv;
perp = [-u(2), u(1)];
L = 0.042 * span;
W = 0.022 * span;
tip  = pts(idx, :) + 0.5 * L * u;
base = pts(idx, :) - 0.5 * L * u;
tri  = [tip; base + W * perp; base - W * perp];
patch(ax, tri(:,1), tri(:,2), col, 'EdgeColor', 'none');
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