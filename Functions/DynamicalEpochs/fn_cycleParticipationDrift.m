function part = fn_cycleParticipationDrift(spike_conv, fs, dyn, nDims, stim_t, stim_names)
% FN_CYCLEPARTICIPATIONDRIFT  Per-cycle neuron participation turnover, recruitment/dropout,
%                             directional drift check, and Evoked-subspace projection.
%
%   part = FN_CYCLEPARTICIPATIONDRIFT(spike_conv, fs, dyn, nDims, stim_t, stim_names)
%
% Statistical tests use 5,000-permutation Mantel tests (permuting cycle indices rather
% than treating shared cycle pairs as independent).
%
% Plot with: fn_plotParticipationDrift(part, dyn, recording_ID, figuresDir)

part = struct('ok', false);
if nargin < 5, stim_t = []; end
if nargin < 6 || isempty(stim_names)
    stim_names = arrayfun(@(k) sprintf('S%d', k), 1:numel(stim_t), 'UniformOutput', false);
end
if ~isfield(dyn, 'ok') || ~dyn.ok || size(dyn.cycle_t, 1) < 3
    fprintf('  Participation drift: skipped (need >= 3 cycles from Section 6).\n');
    return;
end

% Keep caller's RNG state untouched
rngState = rng;
c_rng = onCleanup(@() rng(rngState));
rng(42);

[nN, nFrames] = size(spike_conv);
nCyc = size(dyn.cycle_t, 1);
K    = min(max(round(nDims), 2), nN - 1);
nPermMantel = 5000;

%% 1. Per-cycle neuron participation scores (mean rate & modulation depth)
P_rate = zeros(nN, nCyc);
P_mod  = zeros(nN, nCyc);
for c = 1:nCyc
    f1 = max(round(dyn.cycle_t(c,1) * fs) + 1, 1);
    f2 = min(round(dyn.cycle_t(c,2) * fs), nFrames);
    if f2 - f1 < 5, continue; end
    Xc = double(spike_conv(:, f1:f2));
    P_rate(:, c) = mean(Xc, 2);
    P_mod(:, c)  = std(Xc, 0, 2);
end

max_per_n   = max(P_rate, [], 2);
P_norm      = P_rate ./ max(max_per_n, eps);
active_mask = (P_norm >= 0.20) & (P_rate > 0);   % active if >= 20% of neuron's peak cycle rate

% Pairwise participation similarity across cycles (cosine similarity + Jaccard overlap)
col_norms = max(sqrt(sum(P_rate.^2, 1)), eps);
P_unit    = P_rate ./ col_norms;
cos_sim   = min(max(P_unit' * P_unit, 0), 1);

jaccard_sim = nan(nCyc, nCyc);
for i = 1:nCyc
    for j = 1:nCyc
        u = sum(active_mask(:,i) | active_mask(:,j));
        if u > 0
            jaccard_sim(i,j) = sum(active_mask(:,i) & active_mask(:,j)) / u;
        end
    end
end

%% 2. Step-to-step turnover, recruitment vs. dropout (Hill 2015 check)
step_turnover = nan(nCyc, 1);
n_recruited   = nan(nCyc, 1);
n_dropped     = nan(nCyc, 1);
net_recruit   = nan(nCyc, 1);
frac_active   = mean(active_mask, 1)';

for c = 2:nCyc
    step_turnover(c) = 1 - cos_sim(c, c-1);
    rec = sum(~active_mask(:,c-1) &  active_mask(:,c));
    drp = sum( active_mask(:,c-1) & ~active_mask(:,c));
    n_recruited(c) = rec;
    n_dropped(c)   = drp;
    if (rec + drp) > 0
        net_recruit(c) = (rec - drp) / (rec + drp);
    else
        net_recruit(c) = 0;
    end
end

%% 3. Directional drift check + within-epoch Mantel permutation test
iu = triu(true(nCyc), 1);
[pi_, pj_] = find(iu);
lag_s      = abs(dyn.cycle_mid(pj_) - dyn.cycle_mid(pi_));
psim_pairs = cos_sim(iu);
Ssym       = (dyn.similarity + dyn.similarity') / 2;
lsim_pairs = Ssym(iu);

ep = dyn.epoch_of_cycle(:);
iE = find(strcmp(dyn.ep_labels, 'Evoked'), 1);
iR = find(strcmp(dyn.ep_labels, 'Recovery'), 1);

is_same_ep = (ep(pi_) > 0) & (ep(pi_) == ep(pj_));
is_ER      = false(size(lag_s));
if ~isempty(iE) && ~isempty(iR)
    is_ER = (ep(pi_) == iE & ep(pj_) == iR) | (ep(pi_) == iR & ep(pj_) == iE);
end

% Observed Spearman correlation & within-epoch Mantel permutation test
rho_lag = NaN; p_lag = NaN; p_lag_naive = NaN;
if sum(is_same_ep) >= 4
    x_lag = lag_s(is_same_ep);
    y_sim = psim_pairs(is_same_ep);
    [rho_lag, p_lag_naive] = corr(x_lag, y_sim, 'Type', 'Spearman', 'Rows', 'complete');

    valid_se = isfinite(x_lag) & isfinite(y_sim);
    if sum(valid_se) >= 4
        rx = tiedrank(x_lag(valid_se));
        rx = rx - mean(rx);
        nrx = norm(rx);
        u_ep = unique(ep(ep > 0))';
        ep_idx_cells = arrayfun(@(e) find(ep == e), u_ep, 'UniformOutput', false);

        rho_null = nan(nPermMantel, 1);
        for q = 1:nPermMantel
            perm = (1:nCyc)';
            for m = 1:numel(ep_idx_cells)
                idx_e = ep_idx_cells{m};
                if numel(idx_e) >= 2
                    perm(idx_e) = idx_e(randperm(numel(idx_e)));
                end
            end
            Cp = cos_sim(perm, perm);
            yp = Cp(iu);
            yp = yp(is_same_ep);
            ry = tiedrank(yp(valid_se));
            ry = ry - mean(ry);
            nry = norm(ry);
            if nrx > 0 && nry > 0
                rho_null(q) = (rx' * ry) / (nrx * nry);
            end
        end
        p_lag = (1 + sum(abs(rho_null) >= abs(rho_lag))) / (1 + sum(isfinite(rho_null)));
    end
end

% Lag-matched Evoked <-> Recovery drift expectation
drift = struct('ok', false, 'slope_per_min', NaN, 'intercept', NaN, 'obs_ER', NaN, 'pred_ER', NaN, 'resid_ER', NaN);
if sum(is_same_ep) >= 3 && any(is_ER) && numel(unique(lag_s(is_same_ep))) >= 2
    pf = polyfit(lag_s(is_same_ep), psim_pairs(is_same_ep), 1);
    drift.ok            = true;
    drift.slope_per_min = pf(1) * 60;
    drift.intercept     = pf(2);
    drift.obs_ER        = mean(psim_pairs(is_ER), 'omitnan');
    drift.pred_ER       = mean(polyval(pf, lag_s(is_ER)), 'omitnan');
    drift.resid_ER      = drift.obs_ER - drift.pred_ER;
end

%% 4. Coupling to latent subspace shift (Mantel test) & Evoked subspace projection
[r_couple, p_couple_naive] = corr(1 - psim_pairs, 1 - lsim_pairs, 'Type', 'Spearman', 'Rows', 'complete');

p_couple = NaN;
valid_cp = isfinite(psim_pairs) & isfinite(lsim_pairs);
if sum(valid_cp) >= 4
    rl = tiedrank(1 - lsim_pairs(valid_cp));
    rl = rl - mean(rl);
    nrl = norm(rl);
    r_null = nan(nPermMantel, 1);
    for q = 1:nPermMantel
        perm = randperm(nCyc);
        Cp = cos_sim(perm, perm);
        tp = 1 - Cp(iu);
        rt = tiedrank(tp(valid_cp));
        rt = rt - mean(rt);
        nrt = norm(rt);
        if nrl > 0 && nrt > 0
            r_null(q) = (rt' * rl) / (nrt * nrl);
        end
    end
    p_couple = (1 + sum(abs(r_null) >= abs(r_couple))) / (1 + sum(isfinite(r_null)));
end

% Evoked K-D subspace Q_potent (nN x K)
if ~isempty(iE) && any(ep == iE)
    ev_cyc = find(ep == iE);
    f_ev1 = max(round(dyn.cycle_t(ev_cyc(1), 1) * fs) + 1, 1);
    f_ev2 = min(round(dyn.cycle_t(ev_cyc(end), 2) * fs), nFrames);
else
    f_ev1 = 1; f_ev2 = nFrames;
end
step_svd = max(1, floor((f_ev2 - f_ev1 + 1) / 4000));
X_ev = double(spike_conv(:, f_ev1:step_svd:f_ev2));
X_ev = X_ev - mean(X_ev, 2);
[U_ev, ~, ~] = svd(X_ev, 'econ');
Q_potent = U_ev(:, 1:min(K, size(U_ev, 2)));
chance_potent = size(Q_potent, 2) / nN;

potent_frac = nan(nCyc, 1);
null_frac   = nan(nCyc, 1);
for c = 2:nCyc
    dp = P_rate(:, c) - P_rate(:, c-1);
    n2 = sum(dp.^2);
    if n2 > eps
        dp_pot = Q_potent * (Q_potent' * dp);
        potent_frac(c) = sum(dp_pot.^2) / n2;
        null_frac(c)   = 1 - potent_frac(c);
    end
end

%% 5. Store outputs & print concise summary
part.ok              = true;
part.stim_t          = stim_t;
part.stim_names      = stim_names;
part.P_rate          = P_rate;
part.P_mod           = P_mod;
part.P_norm          = P_norm;
part.active_mask     = active_mask;
part.frac_active     = frac_active;
part.cos_sim         = cos_sim;
part.jaccard_sim     = jaccard_sim;
part.step_turnover   = step_turnover;
part.n_recruited     = n_recruited;
part.n_dropped       = n_dropped;
part.net_recruit     = net_recruit;
part.lag_s           = lag_s;
part.psim_pairs      = psim_pairs;
part.lsim_pairs      = lsim_pairs;
part.is_same_ep      = is_same_ep;
part.is_ER           = is_ER;
part.rho_lag         = rho_lag;
part.p_lag           = p_lag;          % Mantel p-value (within-epoch cycle perm)
part.p_lag_naive     = p_lag_naive;
part.drift           = drift;
part.r_couple        = r_couple;
part.p_couple        = p_couple;       % Mantel p-value (full cycle perm)
part.p_couple_naive  = p_couple_naive;
part.n_perm_mantel   = nPermMantel;
part.potent_frac     = potent_frac;
part.null_frac       = null_frac;
part.chance_potent   = chance_potent;
part.K_potent        = size(Q_potent, 2);

fprintf('  Participation drift (%d neurons x %d cycles, Mantel n=%d):\n', nN, nCyc, nPermMantel);
fprintf('    Directional decay (within-epoch sim vs lag): rho = %.2f (Mantel p = %.4g)\n', rho_lag, p_lag);
if drift.ok
    fprintf('    E<->R participation sim: %.2f observed vs %.2f expected from drift (resid %+.2f)\n', ...
        drift.obs_ER, drift.pred_ER, drift.resid_ER);
end
fprintf('    Turnover vs latent shift: Spearman r = %.2f (Mantel p = %.4g)\n', r_couple, p_couple);
fprintf('    Net recruitment index: mean %+.2f (recruited %.1f vs dropped %.1f neurons/step)\n', ...
    mean(net_recruit, 'omitnan'), mean(n_recruited, 'omitnan'), mean(n_dropped, 'omitnan'));
if ~isempty(iE) && ~isempty(iR)
    fprintf('    Step dP in Evoked %dD subspace: Evoked %.2f | Recovery %.2f (chance %.2f)\n', ...
        part.K_potent, mean(potent_frac(ep == iE), 'omitnan'), ...
        mean(potent_frac(ep == iR), 'omitnan'), chance_potent);
end
end