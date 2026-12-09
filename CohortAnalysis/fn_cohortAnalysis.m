function cohort = fn_cohortAnalysis(RESULTS_DIR, recording_IDs, varargin)
%FN_COHORTANALYSIS  Wrapper for cohort-level (across-recording/animal)
%  analysis of outputs produced by Run_Attractor_Analysis.
%
%   cohort = FN_COHORTANALYSIS(RESULTS_DIR, recording_IDs)
%   cohort = FN_COHORTANALYSIS(..., 'Name', Value, ...)
%
%  PURPOSE
%  -------
%  Run_Attractor_Analysis.m is a SINGLE-RECORDING pipeline: it runs on
%  one animal/session at a time and saves one '<recording_ID>_results.mat'
%  per run. This function pools those per-recording .mat files across animals
%  so the results are ready for cohort-level statistical testing.
%
%  It does not decide or run any statistical test. It only:
%    1. Loads every requested '<recording_ID>_results.mat' from
%       RESULTS_DIR
%    2. Extracts a fixed set of scalar summary metrics per recording
%       into one tidy row-per-animal table
%    3. Returns that table (plus the untouched raw per-recording
%       structs)
%
%  INPUTS
%  ------
%  RESULTS_DIR    - path to the folder containing '<ID>_results.mat'
%                    files (same as cfg.RESULTS_DIR in
%                    Config_UserSettings.m)
%  recording_IDs  - cell array of recording_ID strings to pool, e.g.
%                    {'Animal1_Trial1','Animal2_Trial1','Animal3_Trial1'}
%                    Pass {} or omit to auto-discover every
%                    '*_results.mat' file present in RESULTS_DIR.
%
%  NAME-VALUE PARAMETERS
%  ----------------------
%  'Metrics'    - cellstr, which summary fields to pull out of each
%                 result file (default: the list returned by the local
%                 function fn_defaultCohortMetrics(), below). Restrict
%                 this to only the metrics relevant to your question.
%  'SaveTable'  - true/false, also write the pooled table to
%                 <RESULTS_DIR>/CohortAnalysis_Summary.mat (default: true)
%
%  OUTPUT
%  ------
%  cohort.summaryTable - MATLAB table, one row per recording. Columns =
%                        recording_ID, protocol, + requested Metrics.
%  cohort.raw          - 1xN cell array, the untouched contents of
%                        every loaded '*_results.mat' file, indexed in
%                        the same order as summaryTable's rows (for
%                        anything not captured as a scalar summary,
%                        e.g. full pr_t/pr_v or al_t/al_v timeseries).
%  cohort.missing      - cellstr of recording_IDs that were requested
%                        but had no matching '*_results.mat' file, or
%                        whose file failed to load.


% ---- parse optional Name-Value parameters ---------------------------------
p = inputParser;
addParameter(p, 'Metrics', fn_defaultCohortMetrics(), @iscellstr);
addParameter(p, 'SaveTable', true, @islogical);
parse(p, varargin{:});
metrics    = p.Results.Metrics;
saveTable  = p.Results.SaveTable;

% ---- resolve which files to load ------------------------------------------
if nargin < 2 || isempty(recording_IDs)
    matFiles = dir(fullfile(RESULTS_DIR, '*_results.mat'));
    recording_IDs = erase({matFiles.name}, '_results.mat');
end
recording_IDs = recording_IDs(:)';

% ---- load each recording's results and pull out summary metrics -----------
rows    = {};
rawList = {};
missing = {};

for i = 1:numel(recording_IDs)
    thisID = recording_IDs{i};
    fpath  = fullfile(RESULTS_DIR, sprintf('%s_results.mat', thisID));

    if ~isfile(fpath)
        missing{end+1} = thisID; %#ok<AGROW>
        continue;
    end

    try
        S = load(fpath);
    catch
        missing{end+1} = thisID; %#ok<AGROW>
        continue;
    end

    row = table();
    row.recording_ID = string(thisID);
    row.protocol     = string(fn_getFieldOrNaN(S, 'protocol'));

    for m = 1:numel(metrics)
        row.(metrics{m}) = fn_getFieldOrNaN(S, metrics{m});
    end

    rows{end+1}    = row; %#ok<AGROW>
    rawList{end+1} = S;   %#ok<AGROW>
end

if isempty(rows)
    cohort.summaryTable = table();
else
    cohort.summaryTable = vertcat(rows{:});
end

cohort.raw     = rawList;
cohort.missing = missing;

if ~isempty(missing)
    fprintf('fn_cohortAnalysis: %d recording(s) skipped (no/unreadable results file):\n', numel(missing));
    fprintf('  %s\n', strjoin(missing, ', '));
end

% ---- optionally persist the pooled table -----------------------------------
if saveTable && ~isempty(cohort.summaryTable)
    outPath = fullfile(RESULTS_DIR, 'CohortAnalysis_Summary.mat');
    summaryTable = cohort.summaryTable; %#ok<NASGU>
    save(outPath, 'summaryTable');
    fprintf('fn_cohortAnalysis: pooled %d recording(s) -> %s\n', ...
        height(cohort.summaryTable), outPath);
end

end

% =============================================================================
function metrics = fn_defaultCohortMetrics()
%FN_DEFAULTCOHORTMETRICS  Default scalar summary fields pulled from each
%  '<recording_ID>_results.mat' into the cohort-level summary table.

metrics = { ...
    ... % -- subspace alignment: fixed epochs, then attractor(RR)-defined --
    'align_ER', 'align_ER_corrected', 'chance_lvl', 'nDims_align', ...
    'align_ER_rr', ...
    ... % -- participation ratio: fixed epochs, then attractor(RR)-defined --
    'PR_norm_Baseline', 'PR_norm_Evoked', 'PR_norm_Recovery', ...
    'PR_norm_rr_Baseline', 'PR_norm_rr_AttractorEvoked', 'PR_norm_rr_AttractorRecovery', ...
    ... % -- recurrence rate: self (own-epsilon) per fixed epoch, and cross --
    'RQA_ev_RR', 'RQA_re_RR', 'cross_recur_density', ...
    'epsilon_rr', 'epsilon_re', ...
    ... % -- attractor onset/return timing & detection --
    't_attractor_onset', 't_attractor_return', ...
    'onset_detected', 'return_detected', ...
    ... % -- Section 6: dynamical epochs, causal C2 switch & drift --
    'dyn_nCycles', 'dyn_nClusters', ...
    'dyn_align_withinE', 'dyn_align_withinR', 'dyn_align_ER', ...
    'dyn_c2_switched_imm', 'dyn_c2_switch_lag_s', ...
    'dyn_drift_slope_per_min', 'dyn_drift_obs_ER', 'dyn_drift_pred_ER', ...
    'dyn_boundary_best_t', 'dyn_boundary_best_contrast', ...
    'dyn_landmark_lag_s', 'dyn_landmark_p', ...
    ... % -- Section 6: circular-shift surrogate controls --
    'surr_rot6_real', 'surr_rot6_p', ...
    'surr_contrast_real', 'surr_contrast_p', ...
    'surr_ndim80_real', 'surr_ndim80_p', ...
    ... % -- Section 6b/6c: stimulus phase (time-fraction & jPCA angle) --
    'stim_P9_phase_frac', 'stim_C2_phase_frac', ...
    'stim_P9_jpc_deg', 'stim_C2_jpc_deg', ...
    ... % -- Section 6e: single-neuron participation drift & subspace coupling --
    'part_rho_lag', 'part_p_lag', ...
    'part_drift_obs_ER', 'part_drift_pred_ER', ...
    'part_net_recruit', ...
    'part_r_couple', 'part_p_couple', ...
    'part_potent_preC2', 'part_potent_postC2', 'part_chance_potent' ...
};
end

% =============================================================================
function val = fn_getFieldOrNaN(S, fieldName)
%FN_GETFIELDORNAN  Look up fieldName in struct S, flattening nested structs
%  and indexed vectors into scalar columns and returning NaN when absent.

switch fieldName
    % -- Existing fixed / RR-defined fields --
    case 'RQA_ev_RR'
        val = fn_safeGet(S, {'RQA_ev','RR'});
    case 'RQA_re_RR'
        val = fn_safeGet(S, {'RQA_re','RR'});
    case 'PR_norm_Baseline'
        val = fn_safeIndex(S, 'PR_norm', 1);
    case 'PR_norm_Evoked'
        val = fn_safeIndex(S, 'PR_norm', 2);
    case 'PR_norm_Recovery'
        val = fn_safeIndex(S, 'PR_norm', 3);
    case 'PR_norm_rr_Baseline'
        val = fn_safeIndex(S, 'PR_norm_rr', 1);
    case 'PR_norm_rr_AttractorEvoked'
        val = fn_safeIndex(S, 'PR_norm_rr', 2);
    case 'PR_norm_rr_AttractorRecovery'
        val = fn_safeIndex(S, 'PR_norm_rr', 3);
    case 'align_ER_rr'
        val = fn_safeMatrixIndex(S, 'align_mat_rr', 2, 3);

    % -- Section 6: dynamical epochs, causal C2 switch & drift --
    case 'dyn_nCycles'
        val = fn_safeNumel(S, {'dyn','segment_s'});
    case 'dyn_nClusters'
        val = fn_safeGet(S, {'dyn','nGroups'});
    case 'dyn_align_withinE'
        val = fn_safeEpochSim(S, 'Evoked', 'Evoked');
    case 'dyn_align_withinR'
        val = fn_safeEpochSim(S, 'Recovery', 'Recovery');
    case 'dyn_align_ER'
        val = fn_safeEpochSim(S, 'Evoked', 'Recovery');
    case 'dyn_c2_switched_imm'
        val = fn_safeGet(S, {'dyn','c2_switch','switched_immediately'});
    case 'dyn_c2_switch_lag_s'
        val = fn_safeGet(S, {'dyn','c2_switch','lag_s'});
    case 'dyn_drift_slope_per_min'
        val = fn_safeGet(S, {'dyn','drift','slope_per_min'});
    case 'dyn_drift_obs_ER'
        val = fn_safeGet(S, {'dyn','drift','obs_ER'});
    case 'dyn_drift_pred_ER'
        val = fn_safeGet(S, {'dyn','drift','pred_ER'});
    case 'dyn_boundary_best_t'
        val = fn_safeGet(S, {'dyn','boundary','best_t'});
    case 'dyn_boundary_best_contrast'
        val = fn_safeGet(S, {'dyn','boundary','best_contrast'});
    case 'dyn_landmark_lag_s'
        val = fn_safeGet(S, {'dyn','landmark_test','observed'});
    case 'dyn_landmark_p'
        val = fn_safeGet(S, {'dyn','landmark_test','p'});

    % -- Section 6: circular-shift surrogate controls --
    case 'surr_rot6_real'
        val = fn_safeGet(S, {'dyn_surr','real','rot6'});
    case 'surr_rot6_p'
        val = fn_safeGet(S, {'dyn_surr','p','rot6'});
    case 'surr_contrast_real'
        val = fn_safeGet(S, {'dyn_surr','real','contrast'});
    case 'surr_contrast_p'
        val = fn_safeGet(S, {'dyn_surr','p','contrast'});
    case 'surr_ndim80_real'
        val = fn_safeGet(S, {'dyn_surr','real','ndim80'});
    case 'surr_ndim80_p'
        val = fn_safeGet(S, {'dyn_surr','p','ndim80'});

    % -- Section 6b/6c: stimulus phase --
    case 'stim_P9_phase_frac'
        val = fn_safeGetIdx(S, {'cyc','stim','phase_frac'}, 1);
    case 'stim_C2_phase_frac'
        val = fn_safeGetIdx(S, {'cyc','stim','phase_frac'}, 2);
    case 'stim_P9_jpc_deg'
        val = fn_safeGetIdx(S, {'ph','stim','phase_abs_deg'}, 1);
    case 'stim_C2_jpc_deg'
        val = fn_safeGetIdx(S, {'ph','stim','phase_abs_deg'}, 2);

    % -- Section 6e: participation drift & subspace coupling --
    case 'part_rho_lag'
        val = fn_safeGet(S, {'part','rho_lag'});
    case 'part_p_lag'
        val = fn_safeGet(S, {'part','p_lag'});
    case 'part_drift_obs_ER'
        val = fn_safeGet(S, {'part','drift','obs_ER'});
    case 'part_drift_pred_ER'
        val = fn_safeGet(S, {'part','drift','pred_ER'});
    case 'part_net_recruit'
        val = fn_safeMean(S, {'part','net_recruit'});
    case 'part_r_couple'
        val = fn_safeGet(S, {'part','r_couple'});
    case 'part_p_couple'
        val = fn_safeGet(S, {'part','p_couple'});
    case 'part_potent_preC2'
        val = fn_safePotentSplit(S, 'pre');
    case 'part_potent_postC2'
        val = fn_safePotentSplit(S, 'post');
    case 'part_chance_potent'
        val = fn_safeGet(S, {'part','chance_potent'});

    otherwise
        if isfield(S, fieldName)
            val = S.(fieldName);
        else
            val = NaN;
        end
end
end

% =============================================================================
%  Safe nested-field helpers
% =============================================================================
function val = fn_safeGet(S, fieldChain)
val = NaN;
cur = S;
for k = 1:numel(fieldChain)
    if ~isstruct(cur) || ~isfield(cur, fieldChain{k})
        return;
    end
    cur = cur.(fieldChain{k});
end
if (isnumeric(cur) || islogical(cur)) && isscalar(cur)
    val = double(cur);
end
end

function val = fn_safeGetIdx(S, fieldChain, idx)
val = NaN;
cur = S;
for k = 1:numel(fieldChain)
    if ~isstruct(cur) || ~isfield(cur, fieldChain{k})
        return;
    end
    cur = cur.(fieldChain{k});
end
if (isnumeric(cur) || islogical(cur)) && numel(cur) >= idx
    val = double(cur(idx));
end
end

function val = fn_safeNumel(S, fieldChain)
val = NaN;
cur = S;
for k = 1:numel(fieldChain)
    if ~isstruct(cur) || ~isfield(cur, fieldChain{k})
        return;
    end
    cur = cur.(fieldChain{k});
end
if ~isempty(cur)
    val = double(numel(cur));
end
end

function val = fn_safeMean(S, fieldChain)
val = NaN;
cur = S;
for k = 1:numel(fieldChain)
    if ~isstruct(cur) || ~isfield(cur, fieldChain{k})
        return;
    end
    cur = cur.(fieldChain{k});
end
if isnumeric(cur) && ~isempty(cur)
    val = double(mean(cur(:), 'omitnan'));
end
end

function val = fn_safeEpochSim(S, labA, labB)
val = NaN;
if ~isfield(S, 'dyn') || ~isstruct(S.dyn) || ~isfield(S.dyn, 'ok') || ~S.dyn.ok
    return;
end
if ~isfield(S.dyn, 'epoch_sim') || ~isfield(S.dyn, 'ep_labels')
    return;
end
iA = find(strcmp(S.dyn.ep_labels, labA), 1);
iB = find(strcmp(S.dyn.ep_labels, labB), 1);
if ~isempty(iA) && ~isempty(iB) && size(S.dyn.epoch_sim, 1) >= iA && size(S.dyn.epoch_sim, 2) >= iB
    val = double(S.dyn.epoch_sim(iA, iB));
end
end

function val = fn_safePotentSplit(S, whichHalf)
% Mean fraction of step-to-step participation change in the Evoked K-D subspace
% for pre-C2 (Evoked) vs. post-C2 cycles.
val = NaN;
if ~isfield(S, 'part') || ~isfield(S.part, 'ok') || ~S.part.ok || ~isfield(S.part, 'potent_frac')
    return;
end
if ~isfield(S, 'dyn') || ~isfield(S.dyn, 'cycle_mid')
    return;
end
t_mid = S.dyn.cycle_mid(:);
pf    = S.part.potent_frac(:);
if numel(t_mid) ~= numel(pf), return; end

% Resolve t_C2 (and t_evoked_start if available)
t_C2 = NaN;
if isfield(S.dyn, 'c2_switch') && isfield(S.dyn.c2_switch, 't_C2')
    t_C2 = S.dyn.c2_switch.t_C2;
elseif isfield(S.dyn, 'ep_labels') && isfield(S.dyn, 'ep_bounds')
    iP = find(strcmp(S.dyn.ep_labels, 'Perturbed'), 1);
    if ~isempty(iP), t_C2 = S.dyn.ep_bounds(iP, 1); end
end
if isnan(t_C2), return; end

t_ev = -Inf;
if isfield(S.dyn, 'ep_labels') && isfield(S.dyn, 'ep_bounds')
    iE = find(strcmp(S.dyn.ep_labels, 'Evoked'), 1);
    if ~isempty(iE), t_ev = S.dyn.ep_bounds(iE, 1); end
end

if strcmp(whichHalf, 'pre')
    m = (t_mid >= t_ev) & (t_mid < t_C2);
else
    m = (t_mid >= t_C2);
end
if any(m)
    val = double(mean(pf(m), 'omitnan'));
end
end

function val = fn_safeIndex(S, fieldName, idx)
val = NaN;
if isfield(S, fieldName) && numel(S.(fieldName)) >= idx
    val = S.(fieldName)(idx);
end
end

function val = fn_safeMatrixIndex(S, fieldName, row, col)
val = NaN;
if isfield(S, fieldName)
    M = S.(fieldName);
    if size(M,1) >= row && size(M,2) >= col
        val = M(row, col);
    end
end
end
