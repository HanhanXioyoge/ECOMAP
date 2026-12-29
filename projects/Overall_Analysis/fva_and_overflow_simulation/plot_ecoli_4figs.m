function results = plot_ecoli_4figs(ecModel, gemModel, chenExcelPath, outDir)
% PLOT_ECOLI_4FIGS  Four E. coli figures for ECOMAP and RAVEN
% 1) Fig1_Ecoli_FVA_CDF       CDF of net flux ranges for parent reactions (Fig. 6D)
% 2) Fig2_Ecoli_Overflow      Aerobic overflow simulation with endpoint (Fig. 6E)
% 3) Fig3_Ecoli_ChemoBatch    Aerobic chemostat and batch simulations (Fig. S5C)
% 4) Fig4_Ecoli_kcat_CDF      CDF of enzymeConstraints.kcat (Fig. S5A)
%
% Example call
%   res_ecoli = plot_ecoli_4figs(models_part2.mSA_ABC_SMF_carbon_JB_GAUKS, ...
%                                models_part1.GEM, 'Comparison.xlsx', './model_validation/ecoli_final');

if nargin < 2, gemModel = []; end
if nargin < 3 || isempty(chenExcelPath), chenExcelPath = 'Comparison.xlsx'; end
if nargin < 4 || isempty(outDir), outDir = './model_validation/ecoli'; end
if ~exist(outDir, 'dir'), mkdir(outDir); end

% 1. Reaction IDs and settings for the ecModel and iML1515
cfg.bioRxn   = findBioRxn(ecModel.rxns);
cfg.glcRxn   = findFirstMatch(ecModel.rxns, {'EX_glc__D_e_REV', 'EX_glc__D_e', 'EX_glc_e'});
cfg.acRxn    = findFirstMatch(ecModel.rxns, {'EX_ac_e', 'EX_ac_e_FWD'});
cfg.o2Rxn    = findFirstMatch(ecModel.rxns, {'EX_o2_e_REV', 'EX_o2_e'});
cfg.glcIsRev = isForwardUptake(cfg.glcRxn);
cfg.o2IsRev  = isForwardUptake(cfg.o2Rxn);

% Shared conditions for the FVA comparison
% 'ecMaxGrowth' uses the protein-limited ecModel reference state for both models.
% 'commonFixed' uses a fixed growth rate and a common glucose uptake limit.
cfg.fvaGlcMode    = 'ecMaxGrowth';
cfg.fvaGrowthFrac = 0.99;     % Minimum fraction of maximum growth in ecMaxGrowth mode
cfg.fvaFixedMu    = 0.10;     % Specific growth rate in commonFixed mode (1/h)
cfg.fvaCommonGlc  = 5.0;      % Shared glucose uptake limit in commonFixed mode (mmol/gDCW/h)
cfg.blockedTol    = 1e-7;     % Tolerance for blocked reactions

% Scan grids and aerobic constraints for stages 2 and 3
cfg.useAerobicConstraints = true;
cfg.muGrid        = linspace(0.04, 0.80, 45);
cfg.glcGrid       = linspace(0.50, 10.5, 45);
cfg.acThreshold   = 0.05;     % Acetate overflow threshold (mmol/gDCW/h)

% Figure colors
COL_BLUE   = [0.0000, 0.4470, 0.7410];
COL_LBLUE  = [0.3059, 0.5686, 0.7725]; % Light blue for iML1515
COL_ORANGE = [0.8500, 0.3250, 0.0980]; % Brick red for eciML1515, oxygen and kcat
COL_PURPLE = [0.4940, 0.1840, 0.5560]; % Purple for acetate

% 2. Chemostat measurements and data from Yu Chen's repository
expOv.mu  = [0.04, 0.10, 0.19, 0.29, 0.41, 0.49, 0.60, 0.65];
expOv.glc = [0.90, 1.25, 2.21, 3.36, 4.73, 5.96, 7.86, 9.66];
expOv.ac  = [0.00, 0.00, 0.00, 0.00, 0.00, 1.85, 6.03, 6.78];
expOv.o2  = [2.48, 2.97, 4.96, 10.14, 10.57, 15.24, 12.93, NaN];

[expChm, expBch] = loadChenSwitchData_Ecoli(chenExcelPath);

% 3. Compute the four datasets
fprintf('[E. coli] 1/4 Computing net flux ranges for parent reactions...\n');
fprintf('  [Reaction map] ecModel bio=%s | glc=%s | ac=%s | o2=%s\n', ...
    cfg.bioRxn, cfg.glcRxn, cfg.acRxn, cfg.o2Rxn);
fvaCond = resolveCommonFvaCondition(ecModel, cfg);

rangeGEM = []; fvaTabGEM = table(); activeGemRxns = []; medG = NaN;
if ~isempty(gemModel)
    bioG = findFirstMatch(gemModel.rxns, {'BIOMASS_Ec_iML1515_core_75p37M', 'BIOMASS_Ec_iML1515_WT_75p37M', 'biomass'});
    glcG = findFirstMatch(gemModel.rxns, {'EX_glc__D_e_REV', 'EX_glc__D_e', 'EX_glc_e'});
    o2G  = findFirstMatchOptional(gemModel.rxns, {'EX_o2_e_REV', 'EX_o2_e'});
    fprintf('  [Step 1a] Identifying active GEM parent reactions under shared bounds (bio=%s)...\n', bioG);
    [rangeGEM, fvaTabGEM] = computeParentFvaRaven( ...
        gemModel, bioG, glcG, isForwardUptake(glcG), o2G, cfg, fvaCond, []);
    activeGemRxns = fvaTabGEM.ParentRxnID;
    if ~strcmp(bioG, cfg.bioRxn)
        activeGemRxns(activeGemRxns == string(bioG)) = string(cfg.bioRxn);
    end
    fprintf('  [Step 1b] Computing ecModel FVA for %d active GEM parent reactions...\n', numel(activeGemRxns));
end
[rangeEC, fvaTabEC] = computeParentFvaRaven( ...
    ecModel, cfg.bioRxn, cfg.glcRxn, cfg.glcIsRev, cfg.o2Rxn, cfg, fvaCond, activeGemRxns);

fprintf('[E. coli] 2/4 Simulating overflow metabolism (RAVEN solveLP, aerobicConstraints=%d)...\n', cfg.useAerobicConstraints);
simOv = simulateOverflowRaven(ecModel, cfg, 'acRxn', 'acThreshold');

fprintf('[E. coli] 3/4 Simulating chemostat and batch cultures (RAVEN solveLP, aerobicConstraints=%d)...\n', cfg.useAerobicConstraints);
simSw = simulateSwitchRaven(ecModel, cfg, 'acRxn');

fprintf('[E. coli] 4/4 Reading the enzymeConstraints.kcat distribution...\n');
kcats = extractKcatEcomap(ecModel);

% 4. Plot and export vector graphics
% Figure 1. CDF of flux ranges (Fig. 6D)
f1 = makeBaseFigure([9.0, 7.6]);
ax1 = axes(f1); hold(ax1, 'on');
[xEC, fEC, medEC] = calcLogCDF(rangeEC, 1e-7);
legH = gobjects(0); legL = {};
if ~isempty(rangeGEM)
    [xG, fG, medG] = calcLogCDF(rangeGEM, 1e-7);
    legH(end+1) = plot(ax1, xG, fG, '-', 'Color', COL_LBLUE, 'LineWidth', 1.4);
    legL{end+1} = 'iML1515';
end
legH(end+1) = plot(ax1, xEC, fEC, '-', 'Color', COL_ORANGE, 'LineWidth', 1.4);
legL{end+1} = 'eciML1515';

plot(ax1, [1e-7, 1.05e4], [0.5, 0.5], ':k', 'LineWidth', 1.6);
if ~isempty(rangeGEM)
    plot(ax1, [medG, medG], [0, 0.5], '--', 'Color', COL_LBLUE, 'LineWidth', 1.4);
    plot(ax1, medG, 0.5, 'o', 'Color', COL_LBLUE, 'MarkerSize', 6, 'LineWidth', 1.3);
end
plot(ax1, [medEC, medEC], [0, 0.5], '--', 'Color', COL_ORANGE, 'LineWidth', 1.4);
plot(ax1, medEC, 0.5, 'o', 'Color', COL_ORANGE, 'MarkerSize', 6, 'LineWidth', 1.3);

set(ax1, 'XScale', 'log', 'XLim', [1e-7, 1.05e4], 'YLim', [0, 1.01], ...
    'XTick', 10.^(-6:2:4), 'YTick', 0:0.2:1.0, 'YTickLabel', compose('%.1f', 0:0.2:1.0), ...
    'Box', 'off', 'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 9, 'LineWidth', 0.9);
xlabel(ax1, 'Variability range (mmol/gDCW/h)', 'FontName', 'Arial', 'FontSize', 10);
ylabel(ax1, 'Cumulative Distribution', 'FontName', 'Arial', 'FontSize', 10);
legend(ax1, legH, legL, 'Location', 'northwest', 'Box', 'on', ...
    'EdgeColor', [0.3 0.3 0.3], 'FontName', 'Arial', 'FontSize', 9);
exportFigAll(f1, fullfile(outDir, 'Fig1_Ecoli_FVA_CDF'));

% Figure 2. Overflow metabolism (Fig. 6E)
f2 = makeBaseFigure([9.0, 7.6]);
ax2 = axes(f2); hold(ax2, 'on');
plot(ax2, simOv.mu, simOv.glc, '-', 'Color', COL_BLUE,   'LineWidth', 1.7, 'HandleVisibility', 'off');
plot(ax2, simOv.mu, simOv.byp, '-', 'Color', COL_PURPLE, 'LineWidth', 1.7, 'HandleVisibility', 'off');
plot(ax2, simOv.mu, simOv.o2,  '-', 'Color', COL_ORANGE, 'LineWidth', 1.7, 'HandleVisibility', 'off');

hGlc = plot(ax2, expOv.mu, expOv.glc, 'o', 'Color', COL_BLUE,   'MarkerSize', 5, 'LineWidth', 1.35);
hAc  = plot(ax2, expOv.mu, expOv.ac,  'o', 'Color', COL_PURPLE, 'MarkerSize', 5, 'LineWidth', 1.35);
hO2  = plot(ax2, expOv.mu, expOv.o2,  'o', 'Color', COL_ORANGE, 'MarkerSize', 5, 'LineWidth', 1.35);
if ~isnan(simOv.muCrit)
    plot(ax2, [simOv.muCrit, simOv.muCrit], [0, 20], ':k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
set(ax2, 'XLim', [0, 0.8], 'YLim', [0, 20], 'XTick', 0:0.2:0.8, 'YTick', 0:5:20, ...
    'Box', 'on', 'TickDir', 'in', 'FontName', 'Arial', 'FontSize', 9, 'LineWidth', 0.9);
xlabel(ax2, 'Growth rate (h^{-1})', 'FontName', 'Arial', 'FontSize', 10);
ylabel(ax2, 'Flux (mmol/gDCW/h)',   'FontName', 'Arial', 'FontSize', 10);
legend(ax2, [hGlc, hAc, hO2], {'Glucose', 'Acetate', 'O_2'}, 'Location', 'northwest', ...
    'Box', 'on', 'EdgeColor', [0.3 0.3 0.3], 'FontName', 'Arial', 'FontSize', 9);
exportFigAll(f2, fullfile(outDir, 'Fig2_Ecoli_Overflow'));

% Figure 3. Chemostat and batch cultures (Fig. S5C)
f3 = makeBaseFigure([9.0, 7.6]);
ax3 = axes(f3); hold(ax3, 'on');
hPred = plot(ax3, simSw.glc, simSw.byp, '-k', 'LineWidth', 1.8);
hChm  = plot(ax3, expChm.glc, expChm.ac, '^', 'Color', [0.15 0.15 0.15], 'MarkerSize', 5.5, 'LineWidth', 1.0);
hBch  = plot(ax3, expBch.glc, expBch.ac, 'o', 'Color', [0.15 0.15 0.15], 'MarkerSize', 5.5, 'LineWidth', 1.0);
set(ax3, 'XLim', [0, 12], 'YLim', [0, 8], 'XTick', [0, 5, 10], 'YTick', 0:2:8, ...
    'Box', 'on', 'TickDir', 'in', 'FontName', 'Arial', 'FontSize', 9, 'LineWidth', 0.9);
xlabel(ax3, 'Glucose uptake (mmol/gDCW/h)',     'FontName', 'Arial', 'FontSize', 10);
ylabel(ax3, 'Acetate production (mmol/gDCW/h)', 'FontName', 'Arial', 'FontSize', 10);
legend(ax3, [hPred, hChm, hBch], {'Predicted data', 'Chemostat data', 'Batch data'}, ...
    'Location', 'northwest', 'Box', 'on', 'EdgeColor', [0.3 0.3 0.3], 'FontName', 'Arial', 'FontSize', 8.5);
exportFigAll(f3, fullfile(outDir, 'Fig3_Ecoli_ChemoBatch'));

% Figure 4. CDF of kcat values (Fig. S5A)
f4 = makeBaseFigure([9.0, 7.6]);
ax4 = axes(f4); hold(ax4, 'on');
[xk, fk, medK] = calcLogCDF(kcats, 1e-4);
plot(ax4, xk, fk, '-', 'Color', COL_ORANGE, 'LineWidth', 1.4);
plot(ax4, [1e-3, 1.05e5], [0.5, 0.5], ':k', 'LineWidth', 1.4);
plot(ax4, [medK, medK], [0, 0.5], '--', 'Color', COL_ORANGE, 'LineWidth', 1.3);
plot(ax4, medK, 0.5, 'o', 'Color', COL_ORANGE, 'MarkerSize', 6, 'LineWidth', 1.3);
set(ax4, 'XScale', 'log', 'XLim', [1e-3, 1.05e5], 'YLim', [0, 1.01], ...
    'XTick', [1e-2, 1e0, 1e2, 1e4], 'YTick', 0:0.2:1.0, 'YTickLabel', compose('%.1f', 0:0.2:1.0), ...
    'Box', 'off', 'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 9, 'LineWidth', 0.9);
xlabel(ax4, '{\itk}_{cat} [1/s]', 'FontName', 'Arial', 'FontSize', 10);
ylabel(ax4, 'Cumulative Distribution', 'FontName', 'Arial', 'FontSize', 10);
exportFigAll(f4, fullfile(outDir, 'Fig4_Ecoli_kcat_CDF'));

% 5. Export source data
sdFile = fullfile(outDir, 'SourceData_Ecoli_4figs.xlsx');
if exist(sdFile, 'file'), delete(sdFile); end
writetable(fvaTabEC, sdFile, 'Sheet', 'FVA_ecModel');
if ~isempty(fvaTabGEM), writetable(fvaTabGEM, sdFile, 'Sheet', 'FVA_GEM'); end
writetable(table(simOv.mu(:), simOv.glc(:), simOv.byp(:), simOv.o2(:), ...
    'VariableNames', {'GrowthRate_h_1', 'Glucose_sim', 'Acetate_sim', 'O2_sim'}), sdFile, 'Sheet', 'Overflow_Sim');
writetable(table(expOv.mu(:), expOv.glc(:), expOv.ac(:), expOv.o2(:), ...
    'VariableNames', {'GrowthRate_h_1', 'Glucose_exp', 'Acetate_exp', 'O2_exp'}), sdFile, 'Sheet', 'Overflow_Exp');
writetable(table(simSw.glc(:), simSw.byp(:), ...
    'VariableNames', {'GlucoseUptake_sim', 'Acetate_sim'}), sdFile, 'Sheet', 'Switch_Sim');
writetable(table(expChm.glc(:), expChm.ac(:), ...
    'VariableNames', {'GlucoseUptake_chm', 'Acetate_chm'}), sdFile, 'Sheet', 'Switch_Exp_Chemostat');
writetable(table(expBch.glc(:), expBch.ac(:), ...
    'VariableNames', {'GlucoseUptake_bch', 'Acetate_bch'}), sdFile, 'Sheet', 'Switch_Exp_Batch');
writetable(table(xk(:), fk(:), 'VariableNames', {'kcat_s_1', 'CDF'}), sdFile, 'Sheet', 'kcat_CDF');

results = struct('fvaCond', fvaCond, 'fvaTabEC', fvaTabEC, 'fvaTabGEM', fvaTabGEM, ...
                 'simOv', simOv, 'simSw', simSw, 'kcats', kcats, ...
                 'medGEM', medG, 'medEC', medEC, 'medKcat', medK);

outInfo = what(outDir);
if ~isempty(outInfo), absPath = outInfo.path; else, absPath = outDir; end
fprintf('\n=== [E. coli] Summary statistics ===\n');
fprintf('  FVA Median  : iML1515 = %.4g, eciML1515 = %.4g mmol/gDCW/h\n', medG, medEC);
fprintf('  Overflow    : mu_crit = %.3f h^-1, mu_max_aerobic = %.3f h^-1\n', simOv.muCrit, max(simOv.mu));
fprintf('  kcat Median : %.4g s^-1 (n = %d)\n', medK, numel(kcats));
fprintf('  Output directory: %s\n', absPath);
end

% Local RAVEN and ECOMAP helpers
function rxn = findBioRxn(rxnList)
candidates = {'biomass', 'BIOMASS_Ec_iML1515_core_75p37M', 'BIOMASS_Ec_iML1515_WT_75p37M'};
for i = 1:numel(candidates)
    if any(strcmp(rxnList, candidates{i})), rxn = candidates{i}; return; end
end
idx = find(contains(lower(rxnList), 'biomass'), 1);
if ~isempty(idx), rxn = rxnList{idx}; return; end
error('Biomass reaction not found. Check the model.');
end

function rxn = findFirstMatch(rxnList, candidates)
for i = 1:numel(candidates)
    if any(strcmp(rxnList, candidates{i})), rxn = candidates{i}; return; end
end
error('No matching reaction ID. Candidates: %s', strjoin(candidates, ', '));
end

function rxn = findFirstMatchOptional(rxnList, candidates)
rxn = '';
for i = 1:numel(candidates)
    if any(strcmp(rxnList, candidates{i})), rxn = candidates{i}; return; end
end
end

function tf = isForwardUptake(rxnId)
tf = endsWith(rxnId, '_REV') || endsWith(rxnId, '_reverse');
end

function m = applyAerobicConstraintsEcoli(m)
% Aerobic constraints for PFL and anaerobic fermentation products
pflIdx = find(startsWith(m.rxns, 'PFL'));
if ~isempty(pflIdx)
    m.lb(pflIdx) = 0;
    m.ub(pflIdx) = 0;
end
blockEx = {'EX_lac__D_e', 'EX_pyr_e', 'EX_for_e', 'EX_etoh_e'};
for k = 1:numel(blockEx)
    idx = find(strcmp(m.rxns, blockEx{k}));
    if ~isempty(idx), m.ub(idx) = 0; end
end
end

function m = openUptakeRxn(m, rxnId, isRev, maxRate)
if isRev
    m = setParam(m, 'lb', rxnId, 0);
    m = setParam(m, 'ub', rxnId, maxRate);
    fwdRxn = regexprep(rxnId, '(_REV|_reverse)$', '');
    iF = find(strcmp(m.rxns, fwdRxn), 1);
    if ~isempty(iF), m.lb(iF) = max(0, m.lb(iF)); end
else
    m = setParam(m, 'lb', rxnId, -maxRate);
end
end

function fvaCond = resolveCommonFvaCondition(ecModel, cfg)
% Set identical FVA bounds for both models
if strcmp(cfg.fvaGlcMode, 'ecMaxGrowth')
    m = ecModel;
    m.c(:) = 0;
    m = openUptakeRxn(m, cfg.glcRxn, cfg.glcIsRev, 1000);
    m = openUptakeRxn(m, cfg.o2Rxn,  cfg.o2IsRev,  1000);
    m = setParam(m, 'obj', cfg.bioRxn, 1);
    sol = solveLP(m, 1);
    if isempty(sol.x)
        error('Cannot determine maximum ecModel growth. Check the medium and prot_pool_exchange bounds.');
    end
    idxBio  = find(strcmp(m.rxns, cfg.bioRxn), 1);
    idxGlc  = find(strcmp(m.rxns, cfg.glcRxn), 1);
    muMaxEC = sol.x(idxBio);
    qGlcEC  = abs(sol.x(idxGlc));

    fvaCond.mode   = 'lbBio';
    fvaCond.muVal  = cfg.fvaGrowthFrac * muMaxEC;
    fvaCond.glcMax = 1.01 * qGlcEC;
    fprintf('  [Shared FVA bounds, ecMaxGrowth] mu_max_ec=%.4f -> mu>=%.4f, glucose limit=%.4f\n', ...
        muMaxEC, fvaCond.muVal, fvaCond.glcMax);
else
    fvaCond.mode   = 'eqBio';
    fvaCond.muVal  = cfg.fvaFixedMu;
    fvaCond.glcMax = cfg.fvaCommonGlc;
    fprintf('  [Shared FVA bounds, commonFixed] mu=%.4f, glucose limit=%.4f\n', ...
        fvaCond.muVal, fvaCond.glcMax);
end
end

function [ranges, fvaTab] = computeParentFvaRaven(model, bioRxn, glcRxn, glcIsRev, o2Rxn, cfg, fvaCond, targetParents)
m = model;
m.c(:) = 0;

if ~isempty(o2Rxn)
    m = openUptakeRxn(m, o2Rxn, isForwardUptake(o2Rxn), 1000);
end
m = openUptakeRxn(m, glcRxn, glcIsRev, fvaCond.glcMax);

if strcmp(fvaCond.mode, 'lbBio')
    m = setParam(m, 'lb', bioRxn, fvaCond.muVal);
else
    m = setParam(m, 'eq', bioRxn, fvaCond.muVal);
end

% 1. Group reactions by parent ID using ECOMAP conventions
rxns = string(m.rxns(:));
keepIdx = find( ...
    ~startsWith(rxns, "usage_prot_") & ...
    ~startsWith(rxns, "draw_prot_") & ...
    rxns ~= "prot_pool_exchange");

subRxns  = rxns(keepIdx);
baseRxns = regexprep(subRxns, '_EXP_[0-9]+$', '');
isRev    = endsWith(baseRxns, "_REV");
baseRxns = regexprep(baseRxns, '_REV$', '');
baseRxns = regexprep(baseRxns, '^[0-9]{3}_', '');

[parentIDs, ~, ~] = unique(baseRxns, 'stable');
if ~isempty(targetParents)
    matched = intersect(string(targetParents(:)), parentIDs, 'stable');
    if ~isempty(matched), parentIDs = matched; end
end
nP   = numel(parentIDs);
minF = nan(nP, 1);
maxF = nan(nP, 1);

[~, mapGrp] = ismember(baseRxns, parentIDs);
fwdIdxCell  = cell(nP, 1);
revIdxCell  = cell(nP, 1);
for k = 1:numel(keepIdx)
    g = mapGrp(k);
    if g == 0, continue; end
    if isRev(k), revIdxCell{g}(end+1) = keepIdx(k);
    else,        fwdIdxCell{g}(end+1) = keepIdx(k); end
end

% 2. Skip reactions with both bounds set to zero
needSolve = false(nP, 1);
for p = 1:nP
    allIdx = [fwdIdxCell{p}, revIdxCell{p}];
    if any(abs(m.lb(allIdx)) > 1e-12 | abs(m.ub(allIdx)) > 1e-12)
        needSolve(p) = true;
    end
end
minF(~needSolve) = 0;
maxF(~needSolve) = 0;
solveList = find(needSolve);
nSolve    = numel(solveList);

% 3. Gurobi dual simplex with one thread per worker and optional parfor
useGurobiDirect = (exist('gurobi', 'file') == 2 || exist('gurobi', 'file') == 3) && size(m.b, 2) == 1;
tStart = tic;

if useGurobiDirect
    S_mat     = sparse(m.S);
    b_vec     = full(m.b(:));
    sense_vec = repmat('=', size(m.S, 1), 1);
    lb_vec    = full(m.lb(:));
    ub_vec    = full(m.ub(:));
    nVar      = numel(m.rxns);

    gParams   = struct('OutputFlag', 0, 'Threads', 1, 'Method', 1, ...
                       'FeasibilityTol', 1e-9, 'OptimalityTol', 1e-9);
    gFallback = struct('OutputFlag', 0, 'Threads', 1, 'Method', -1, ...
                       'NumericFocus', 2, 'ScaleFlag', 2, ...
                       'FeasibilityTol', 1e-9, 'OptimalityTol', 1e-9);

    gmChk = struct('A', S_mat, 'rhs', b_vec, 'sense', sense_vec, ...
                   'lb', lb_vec, 'ub', ub_vec, 'obj', zeros(nVar, 1), 'modelsense', 'max');
    rChk = gurobi(gmChk, gParams);
    if ~ismember(rChk.status, {'OPTIMAL', 'SUBOPTIMAL'})
        rChk = gurobi(gmChk, gFallback);
    end
    fprintf('  [Preflight] Gurobi feasibility status = %s\n', rChk.status);
    if ~ismember(rChk.status, {'OPTIMAL', 'SUBOPTIMAL'})
        error('Gurobi returned %s under the shared FVA constraints. Stopping.', rChk.status);
    end

    usePar = false;
    if license('test', 'Distrib_Computing_Toolbox') && exist('parpool', 'file') == 2
        pool = gcp('nocreate');
        if isempty(pool)
            try, pool = parpool('local'); catch, pool = []; end
        end
        usePar = ~isempty(pool);
    end
    fprintf('  -> Gurobi working on %d reactions (parfor=%d)\n', nSolve, usePar);

    chunkSize = 800;
    for cStart = 1:chunkSize:nSolve
        cEnd   = min(cStart + chunkSize - 1, nSolve);
        idxSub = solveList(cStart:cEnd);
        nC     = numel(idxSub);
        fwdC   = fwdIdxCell(idxSub);
        revC   = revIdxCell(idxSub);
        maxC   = nan(nC, 1);
        minC   = nan(nC, 1);

        if usePar
            parfor k = 1:nC
                cVec = zeros(nVar, 1);
                cVec(fwdC{k}) =  1;
                cVec(revC{k}) = -1;
                gm = struct('A', S_mat, 'rhs', b_vec, 'sense', sense_vec, ...
                            'lb', lb_vec, 'ub', ub_vec, 'obj', cVec, 'modelsense', 'max');
                rMax = gurobi(gm, gParams);
                if ~strcmp(rMax.status, 'OPTIMAL'), rMax = gurobi(gm, gFallback); end
                if ismember(rMax.status, {'OPTIMAL', 'SUBOPTIMAL'}) && isfield(rMax, 'objval')
                    maxC(k) = rMax.objval;
                end

                gm.modelsense = 'min';
                rMin = gurobi(gm, gParams);
                if ~strcmp(rMin.status, 'OPTIMAL'), rMin = gurobi(gm, gFallback); end
                if ismember(rMin.status, {'OPTIMAL', 'SUBOPTIMAL'}) && isfield(rMin, 'objval')
                    minC(k) = rMin.objval;
                end
            end
        else
            gm = struct('A', S_mat, 'rhs', b_vec, 'sense', sense_vec, ...
                        'lb', lb_vec, 'ub', ub_vec, 'obj', zeros(nVar, 1), 'modelsense', 'max');
            for k = 1:nC
                cVec = zeros(nVar, 1);
                cVec(fwdC{k}) =  1;
                cVec(revC{k}) = -1;
                gm.obj = cVec;
                gm.modelsense = 'max';
                rMax = gurobi(gm, gParams);
                if ~strcmp(rMax.status, 'OPTIMAL'), rMax = gurobi(gm, gFallback); end
                if ismember(rMax.status, {'OPTIMAL', 'SUBOPTIMAL'}) && isfield(rMax, 'objval')
                    maxC(k) = rMax.objval;
                end

                gm.modelsense = 'min';
                rMin = gurobi(gm, gParams);
                if ~strcmp(rMin.status, 'OPTIMAL'), rMin = gurobi(gm, gFallback); end
                if ismember(rMin.status, {'OPTIMAL', 'SUBOPTIMAL'}) && isfield(rMin, 'objval')
                    minC(k) = rMin.objval;
                end
            end
        end

        maxF(idxSub) = maxC;
        minF(idxSub) = minC;
        elapsed = toc(tStart);
        eta = elapsed / cEnd * (nSolve - cEnd);
        fprintf('     Progress: %d / %d (%.1fs elapsed, %.1fs remaining)\n', cEnd, nSolve, elapsed, eta);
    end
else
    fprintf('  -> Solving %d parent reactions with RAVEN solveLP\n', nSolve);
    nVar = numel(m.rxns);
    for ii = 1:nSolve
        p = solveList(ii);
        cVec = zeros(nVar, 1);
        cVec(fwdIdxCell{p}) =  1;
        cVec(revIdxCell{p}) = -1;
        m.c = cVec;
        sMax = solveLP(m);
        if ~isempty(sMax.x), maxF(p) = cVec' * sMax.x; end
        m.c = -cVec;
        sMin = solveLP(m);
        if ~isempty(sMin.x), minF(p) = cVec' * sMin.x; end
        if mod(ii, 200) == 0 || ii == nSolve
            fprintf('     Progress: %d / %d (%.1fs elapsed)\n', ii, nSolve, toc(tStart));
        end
    end
end

valid      = isfinite(minF) & isfinite(maxF);
isBlocked  = (abs(minF) < cfg.blockedTol) & (abs(maxF) < cfg.blockedTol);
keepActive = valid & ~isBlocked;

fluxRange = max(0, maxF - minF);
ranges    = fluxRange(keepActive);
fvaTab    = table(parentIDs(keepActive), minF(keepActive), maxF(keepActive), ranges, ...
    'VariableNames', {'ParentRxnID', 'MinFlux', 'MaxFlux', 'VariabilityRange'});
fprintf('  -> Done (%.1fs). Valid solutions: %d. Active parent reactions: %d / %d. Median range = %.4g\n', ...
    toc(tStart), sum(valid), sum(keepActive), nP, median(ranges));
end

function sim = simulateOverflowRaven(ecModel, cfg, bypField, threshField)
% Stage 2. Growth scan with aerobic constraints and parsimonious flux estimates
bypRxn = cfg.(bypField);
idxBio = find(strcmp(ecModel.rxns, cfg.bioRxn), 1);
idxGlc = find(strcmp(ecModel.rxns, cfg.glcRxn), 1);
idxByp = find(strcmp(ecModel.rxns, bypRxn), 1);
idxO2  = find(strcmp(ecModel.rxns, cfg.o2Rxn),  1);

mBase = ecModel;
if cfg.useAerobicConstraints
    mBase = applyAerobicConstraintsEcoli(mBase);
end
mBase = openUptakeRxn(mBase, cfg.glcRxn, cfg.glcIsRev, 1000);
mBase = openUptakeRxn(mBase, cfg.o2Rxn,  cfg.o2IsRev,  1000);

% Skip infeasible grid points and include the endpoint at 0.999 times maximum growth
mMax = mBase;
mMax.c(:) = 0;
mMax = setParam(mMax, 'obj', cfg.bioRxn, 1);
solMax = solveLP(mMax);

muList = cfg.muGrid(:);
if ~isempty(solMax.x) && (~isfield(solMax, 'stat') || solMax.stat == 1)
    muPeak = 0.999 * solMax.x(idxBio);
    muList = muList(muList < muPeak);
    if muPeak >= cfg.muGrid(1) && muPeak <= cfg.muGrid(end)
        muList = unique([muList; muPeak]);
    end
end

n   = numel(muList);
glc = nan(n,1); byp = nan(n,1); o2 = nan(n,1);

for i = 1:n
    m = setParam(mBase, 'eq', cfg.bioRxn, muList(i));
    m.c(:) = 0;
    m = setParam(m, 'obj', cfg.glcRxn, ternary(cfg.glcIsRev, -1, 1));
    sol = solveLP(m, 1);
    if ~isempty(sol.x) && (~isfield(sol, 'stat') || sol.stat == 1)
        glc(i) = abs(sol.x(idxGlc));
        byp(i) = max(0, sol.x(idxByp));
        o2(i)  = abs(sol.x(idxO2));
    end
end
valid   = ~isnan(glc);
sim.mu  = muList(valid);
sim.glc = glc(valid);
sim.byp = byp(valid);
sim.o2  = o2(valid);
idxCrit = find(sim.byp > cfg.(threshField), 1, 'first');
if ~isempty(idxCrit) && idxCrit > 1
    sim.muCrit = sim.mu(idxCrit - 1);
else
    sim.muCrit = NaN;
end
fprintf('  -> Valid overflow points %d / %d, mu_crit = %.3f h^-1, max mu = %.3f h^-1\n', ...
    numel(sim.mu), n, sim.muCrit, max(sim.mu));
end

function sim = simulateSwitchRaven(ecModel, cfg, bypField)
% Stage 3. Growth and parsimonious fluxes across glucose uptake limits
gList  = cfg.glcGrid(:);
n      = numel(gList);
glc    = nan(n,1); byp = nan(n,1);
bypRxn = cfg.(bypField);
idxGlc = find(strcmp(ecModel.rxns, cfg.glcRxn), 1);
idxByp = find(strcmp(ecModel.rxns, bypRxn), 1);

mBase = ecModel;
if cfg.useAerobicConstraints
    mBase = applyAerobicConstraintsEcoli(mBase);
end
mBase = openUptakeRxn(mBase, cfg.o2Rxn, cfg.o2IsRev, 1000);
mBase.c(:) = 0;
mBase = setParam(mBase, 'obj', cfg.bioRxn, 1);

for i = 1:n
    if cfg.glcIsRev
        m = openUptakeRxn(mBase, cfg.glcRxn, true, gList(i));
    else
        m = setParam(mBase, 'lb', cfg.glcRxn, -gList(i));
        m = setParam(m,     'ub', cfg.glcRxn, 0);
    end
    sol = solveLP(m, 1);
    if ~isempty(sol.x) && (~isfield(sol, 'stat') || sol.stat == 1)
        glc(i) = abs(sol.x(idxGlc));
        byp(i) = max(0, sol.x(idxByp));
    end
end
valid   = ~isnan(glc);
sim.glc = glc(valid);
sim.byp = byp(valid);
fprintf('  -> Valid chemostat and batch points: %d / %d\n', numel(sim.glc), n);
end

function kcats = extractKcatEcomap(ecModel)
if isfield(ecModel, 'enzymeConstraints') && isfield(ecModel.enzymeConstraints, 'kcat')
    kcats = ecModel.enzymeConstraints.kcat(:);
elseif isfield(ecModel, 'ec') && isfield(ecModel.ec, 'kcat')
    kcats = ecModel.ec.kcat(:);
elseif isfield(ecModel, 'kcat')
    kcats = ecModel.kcat(:);
else
    error('The model has neither enzymeConstraints.kcat nor ec.kcat.');
end
kcats = kcats(isfinite(kcats) & kcats > 0);
end

function [x, f, medVal] = calcLogCDF(vals, minClamp)
vals = vals(isfinite(vals));
if isempty(vals)
    error('calcLogCDF received no valid flux or kcat values. Check the preflight log.');
end
medVal = max(median(vals), minClamp);
vals(vals < minClamp) = minClamp;
[f, x] = ecdf(vals);
end

function [chm, bch] = loadChenSwitchData_Ecoli(excelPath)
if exist(excelPath, 'file')
    try
        sheets = sheetnames(excelPath);
        idx = find(contains(lower(sheets), 'ecoli'), 1);
        if ~isempty(idx)
            T = readtable(excelPath, 'Sheet', sheets{idx});
            vars = lower(T.Properties.VariableNames);
            if any(contains(vars, 'chm')) && any(contains(vars, 'bch'))
                chm.glc = rmmissing(T{:, find(contains(vars,'chm') & contains(vars,'glc'), 1)});
                chm.ac  = rmmissing(T{:, find(contains(vars,'chm') & contains(vars,'ac'),  1)});
                bch.glc = rmmissing(T{:, find(contains(vars,'bch') & contains(vars,'glc'), 1)});
                bch.ac  = rmmissing(T{:, find(contains(vars,'bch') & contains(vars,'ac'),  1)});
                fprintf('  -> Loaded E. coli data from %s [%s] (Yu Chen)\n', excelPath, sheets{idx});
                return;
            end
        end
    catch ME
        warning('Could not read %s (%s). Using built-in data.', excelPath, ME.message);
    end
end
chm.glc = [0.80, 1.00, 1.35, 1.80, 1.95, 2.00, 2.25, 2.55, 3.00, 3.25, ...
           3.55, 3.65, 4.10, 4.70, 5.10, 5.55, 5.65, 6.40, 6.65, 6.80, ...
           7.30, 7.60, 7.85];
chm.ac  = [0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, ...
           0.00, 0.08, 0.00, 0.00, 0.72, 0.45, 1.32, 1.25, 1.65, 1.95, ...
           2.50, 4.75, 6.08];
bch.glc = [7.55, 8.55, 8.60, 9.60];
bch.ac  = [2.72, 3.92, 4.30, 6.75];
end

function fig = makeBaseFigure(sizeCm)
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2, 2, sizeCm(1), sizeCm(2)]);
set(fig, 'Renderer', 'painters');
end

function exportFigAll(fig, basePath)
set(fig, 'Renderer', 'painters');
print(fig, [basePath '.svg'], '-dsvg', '-painters');
exportgraphics(fig, [basePath '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'white');
exportgraphics(fig, [basePath '.png'], 'Resolution', 600, 'BackgroundColor', 'white');
end

function out = ternary(cond, a, b)
if cond, out = a; else, out = b; end
end