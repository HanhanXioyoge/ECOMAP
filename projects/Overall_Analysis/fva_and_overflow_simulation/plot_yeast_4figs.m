function results = plot_yeast_4figs(ecModel, gemModel, chenExcelPath, outDir)
% PLOT_YEAST_4FIGS  Four yeast figures for ECOMAP and RAVEN
% 1) Fig1_Yeast_FVA_CDF       CDF of net flux ranges for parent reactions (Fig. 6F)
% 2) Fig2_Yeast_Overflow      Crabtree effect (Fig. 6G, van Hoek 1998)
% 3) Fig3_Yeast_ChemoBatch    Chemostat and batch simulations (Fig. S5D, glucose vs ethanol)
% 4) Fig4_Yeast_kcat_CDF      CDF of enzymeConstraints.kcat (Fig. S5B)
%
% Example call
%   res_yeast = plot_yeast_4figs(ecModel, model, 'Comparison.xlsx', './model_validation/yeast');

if nargin < 2, gemModel = []; end
if nargin < 3 || isempty(chenExcelPath), chenExcelPath = 'Comparison.xlsx'; end
if nargin < 4 || isempty(outDir), outDir = './model_validation/yeast'; end
if ~exist(outDir, 'dir'), mkdir(outDir); end

% 1. Reaction IDs and settings for Yeast9 and ecYeast9
cfg.bioRxn   = findFirstMatch(ecModel.rxns, {'r_2111', 'r_4041'});
cfg.glcRxn   = findFirstMatch(ecModel.rxns, {'r_1714', 'r_1714_REV'});
cfg.etohRxn  = findFirstMatch(ecModel.rxns, {'r_1761', 'r_1761_FWD'});
cfg.o2Rxn    = findFirstMatch(ecModel.rxns, {'r_1992', 'r_1992_REV'});
cfg.glcIsRev = isForwardUptake(ecModel, cfg.glcRxn);
cfg.o2IsRev  = isForwardUptake(ecModel, cfg.o2Rxn);

% Shared conditions for the FVA comparison
% 'ecMaxGrowth' uses the protein-limited ecModel reference state for both models.
% 'commonFixed' uses a fixed growth rate and a common glucose uptake limit.
cfg.fvaGlcMode    = 'ecMaxGrowth';
cfg.fvaGrowthFrac = 0.99;     % Minimum fraction of maximum growth in ecMaxGrowth mode
cfg.fvaFixedMu    = 0.10;     % Specific growth rate in commonFixed mode (1/h)
cfg.fvaCommonGlc  = 5.0;      % Shared glucose uptake limit in commonFixed mode (mmol/gDCW/h)
cfg.blockedTol    = 1e-7;     % Tolerance for blocked reactions

% Scan grids for stages 2 and 3
cfg.muGrid        = linspace(0.025, 0.40, 45);
cfg.glcGrid       = linspace(0.30,  22.0, 50);
cfg.etohThreshold = 0.05;     % Ethanol overflow threshold (mmol/gDCW/h)

% Figure colors
COL_BLUE   = [0.0000, 0.4470, 0.7410];
COL_LBLUE  = [0.3059, 0.5686, 0.7725]; % Light blue for the yeast GEM and kcat
COL_GOLD   = [0.9290, 0.6940, 0.1250]; % Amber for ecYeast
COL_ORANGE = [0.8500, 0.3250, 0.0980]; % Brick red for oxygen
COL_PURPLE = [0.4940, 0.1840, 0.5560]; % Purple for ethanol

% 2. Measurements from van Hoek (1998) and Yu Chen's repository
expOv.mu   = [0.025, 0.05, 0.10, 0.15, 0.20, 0.25, 0.28, 0.30, 0.35, 0.40];
expOv.glc  = [0.33,  0.61, 1.10, 1.72, 2.31, 2.81, 3.41, 4.51, 8.59, 11.10];
expOv.etoh = [0.00,  0.00, 0.00, 0.00, 0.00, 0.00, 0.13, 2.31, 9.48, 13.90];
expOv.o2   = [0.78,  1.28, 2.51, 3.91, 5.29, 7.00, 7.40, 6.10, 5.09,  3.70];

[expChm, expBch] = loadChenSwitchData_Yeast(chenExcelPath);

% 3. Compute the four datasets
fprintf('[S. cerevisiae] 1/4 Computing net flux ranges for parent reactions...\n');
fvaCond = resolveCommonFvaCondition(ecModel, cfg);

rangeGEM = []; fvaTabGEM = table(); activeGemRxns = []; medG = NaN;
if ~isempty(gemModel)
    bioG = findFirstMatch(gemModel.rxns, {'r_2111', 'r_4041'});
    glcG = findFirstMatch(gemModel.rxns, {'r_1714', 'r_1714_REV'});
    o2G  = findFirstMatchOptional(gemModel.rxns, {'r_1992', 'r_1992_REV'});
    fprintf('  [Step 1a] Identifying active GEM parent reactions under shared bounds...\n');
    [rangeGEM, fvaTabGEM] = computeParentFvaRaven( ...
        gemModel, bioG, glcG, isForwardUptake(gemModel, glcG), o2G, cfg, fvaCond, []);
    activeGemRxns = fvaTabGEM.ParentRxnID;
    fprintf('  [Step 1b] Computing ecModel FVA for %d active GEM parent reactions...\n', numel(activeGemRxns));
end
[rangeEC, fvaTabEC] = computeParentFvaRaven( ...
    ecModel, cfg.bioRxn, cfg.glcRxn, cfg.glcIsRev, cfg.o2Rxn, cfg, fvaCond, activeGemRxns);

fprintf('[S. cerevisiae] 2/4 Simulating the Crabtree effect...\n');
simOv = simulateOverflowRaven(ecModel, cfg, 'etohRxn', 'etohThreshold');

fprintf('[S. cerevisiae] 3/4 Simulating chemostat and batch cultures...\n');
simSw = simulateSwitchRaven(ecModel, cfg, 'etohRxn');

fprintf('[S. cerevisiae] 4/4 Reading the enzymeConstraints.kcat distribution...\n');
kcats = extractKcatEcomap(ecModel);

% 4. Plot and export vector graphics
% Figure 1. CDF of flux ranges (Fig. 6F)
f1 = makeBaseFigure([9.0, 7.6]);
ax1 = axes(f1); hold(ax1, 'on');
[xEC, fEC, medEC] = calcLogCDF(rangeEC, 1e-7);
legH = gobjects(0); legL = {};
if ~isempty(rangeGEM)
    [xG, fG, medG] = calcLogCDF(rangeGEM, 1e-7);
    legH(end+1) = plot(ax1, xG, fG, '-', 'Color', COL_LBLUE, 'LineWidth', 1.4);
    legL{end+1} = 'Yeast';
end
legH(end+1) = plot(ax1, xEC, fEC, '-', 'Color', COL_GOLD, 'LineWidth', 1.4);
legL{end+1} = 'ecYeast';

plot(ax1, [1e-7, 1e4], [0.5, 0.5], ':k', 'LineWidth', 1.6);
if ~isempty(rangeGEM)
    plot(ax1, [medG, medG], [0, 0.5], '--', 'Color', COL_LBLUE, 'LineWidth', 1.4);
    plot(ax1, medG, 0.5, 'o', 'Color', COL_LBLUE, 'MarkerSize', 6, 'LineWidth', 1.3);
end
plot(ax1, [medEC, medEC], [0, 0.5], '--', 'Color', COL_GOLD, 'LineWidth', 1.4);
plot(ax1, medEC, 0.5, 'o', 'Color', COL_GOLD, 'MarkerSize', 6, 'LineWidth', 1.3);

set(ax1, 'XScale', 'log', 'XLim', [1e-7, 1e4], 'YLim', [0, 1.0], ...
    'XTick', 10.^(-6:2:4), 'YTick', 0:0.2:1.0, 'YTickLabel', compose('%.1f', 0:0.2:1.0), ...
    'Box', 'off', 'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 9, 'LineWidth', 0.9);
xlabel(ax1, 'Variability range (mmol/gDCW/h)', 'FontName', 'Arial', 'FontSize', 10);
ylabel(ax1, 'Cumulative Distribution', 'FontName', 'Arial', 'FontSize', 10);
legend(ax1, legH, legL, 'Location', 'northwest', 'Box', 'on', ...
    'EdgeColor', [0.3 0.3 0.3], 'FontName', 'Arial', 'FontSize', 9);
exportFigAll(f1, fullfile(outDir, 'Fig1_Yeast_FVA_CDF'));

% Figure 2. Crabtree effect (Fig. 6G)
f2 = makeBaseFigure([9.0, 7.6]);
ax2 = axes(f2); hold(ax2, 'on');
plot(ax2, simOv.mu, simOv.glc, '-', 'Color', COL_BLUE,   'LineWidth', 1.7, 'HandleVisibility', 'off');
plot(ax2, simOv.mu, simOv.byp, '-', 'Color', COL_PURPLE, 'LineWidth', 1.7, 'HandleVisibility', 'off');
plot(ax2, simOv.mu, simOv.o2,  '-', 'Color', COL_ORANGE, 'LineWidth', 1.7, 'HandleVisibility', 'off');

hGlc  = plot(ax2, expOv.mu, expOv.glc,  'o', 'Color', COL_BLUE,   'MarkerSize', 5, 'LineWidth', 1.35);
hEtoh = plot(ax2, expOv.mu, expOv.etoh, 'o', 'Color', COL_PURPLE, 'MarkerSize', 5, 'LineWidth', 1.35);
hO2   = plot(ax2, expOv.mu, expOv.o2,   'o', 'Color', COL_ORANGE, 'MarkerSize', 5, 'LineWidth', 1.35);
if ~isnan(simOv.muCrit)
    plot(ax2, [simOv.muCrit, simOv.muCrit], [0, 15], ':k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
set(ax2, 'XLim', [0, 0.4], 'YLim', [0, 15], 'XTick', 0:0.1:0.4, 'YTick', 0:5:15, ...
    'Box', 'on', 'TickDir', 'in', 'FontName', 'Arial', 'FontSize', 9, 'LineWidth', 0.9);
xlabel(ax2, 'Growth rate (h^{-1})', 'FontName', 'Arial', 'FontSize', 10);
ylabel(ax2, 'Flux (mmol/gDCW/h)',   'FontName', 'Arial', 'FontSize', 10);
legend(ax2, [hGlc, hEtoh, hO2], {'Glucose', 'Ethanol', 'O_2'}, 'Location', 'northwest', ...
    'Box', 'on', 'EdgeColor', [0.3 0.3 0.3], 'FontName', 'Arial', 'FontSize', 9);
exportFigAll(f2, fullfile(outDir, 'Fig2_Yeast_Overflow'));

% Figure 3. Chemostat and batch cultures (Fig. S5D)
f3 = makeBaseFigure([9.0, 7.6]);
ax3 = axes(f3); hold(ax3, 'on');
hPred = plot(ax3, simSw.glc, simSw.byp, '-k', 'LineWidth', 1.8);
hChm  = plot(ax3, expChm.glc, expChm.etoh, '^', 'Color', [0.15 0.15 0.15], 'MarkerSize', 5.5, 'LineWidth', 1.0);
hBch  = plot(ax3, expBch.glc, expBch.etoh, 'o', 'Color', [0.15 0.15 0.15], 'MarkerSize', 5.5, 'LineWidth', 1.0);
set(ax3, 'XLim', [0, 25], 'YLim', [0, 40], 'XTick', 0:5:25, 'YTick', 0:10:40, ...
    'Box', 'on', 'TickDir', 'in', 'FontName', 'Arial', 'FontSize', 9, 'LineWidth', 0.9);
xlabel(ax3, 'Glucose uptake (mmol/gDCW/h)',     'FontName', 'Arial', 'FontSize', 10);
ylabel(ax3, 'Ethanol production (mmol/gDCW/h)', 'FontName', 'Arial', 'FontSize', 10);
legend(ax3, [hPred, hChm, hBch], {'Predicted data', 'Chemostat data', 'Batch data'}, ...
    'Location', 'northwest', 'Box', 'on', 'EdgeColor', [0.3 0.3 0.3], 'FontName', 'Arial', 'FontSize', 8.5);
exportFigAll(f3, fullfile(outDir, 'Fig3_Yeast_ChemoBatch'));

% Figure 4. CDF of kcat values (Fig. S5B)
f4 = makeBaseFigure([9.0, 7.6]);
ax4 = axes(f4); hold(ax4, 'on');
[xk, fk, medK] = calcLogCDF(kcats, 1e-4);
plot(ax4, xk, fk, '-', 'Color', COL_LBLUE, 'LineWidth', 1.4);
plot(ax4, [1e-3, 1e5], [0.5, 0.5], ':k', 'LineWidth', 1.4);
plot(ax4, [medK, medK], [0, 0.5], '--', 'Color', COL_LBLUE, 'LineWidth', 1.3);
plot(ax4, medK, 0.5, 'o', 'Color', COL_LBLUE, 'MarkerSize', 6, 'LineWidth', 1.3);
set(ax4, 'XScale', 'log', 'XLim', [1e-3, 1e5], 'YLim', [0, 1.0], ...
    'XTick', [1e-2, 1e0, 1e2, 1e4], 'YTick', 0:0.2:1.0, 'YTickLabel', compose('%.1f', 0:0.2:1.0), ...
    'Box', 'off', 'TickDir', 'out', 'FontName', 'Arial', 'FontSize', 9, 'LineWidth', 0.9);
xlabel(ax4, '{\itk}_{cat} [1/s]', 'FontName', 'Arial', 'FontSize', 10);
ylabel(ax4, 'Cumulative Distribution', 'FontName', 'Arial', 'FontSize', 10);
exportFigAll(f4, fullfile(outDir, 'Fig4_Yeast_kcat_CDF'));

% 5. Export source data
sdFile = fullfile(outDir, 'SourceData_Yeast_4figs.xlsx');
if exist(sdFile, 'file'), delete(sdFile); end
writetable(fvaTabEC, sdFile, 'Sheet', 'FVA_ecModel');
if ~isempty(fvaTabGEM), writetable(fvaTabGEM, sdFile, 'Sheet', 'FVA_GEM'); end
writetable(table(simOv.mu(:), simOv.glc(:), simOv.byp(:), simOv.o2(:), ...
    'VariableNames', {'GrowthRate_h_1', 'Glucose_sim', 'Ethanol_sim', 'O2_sim'}), sdFile, 'Sheet', 'Overflow_Sim');
writetable(table(expOv.mu(:), expOv.glc(:), expOv.etoh(:), expOv.o2(:), ...
    'VariableNames', {'GrowthRate_h_1', 'Glucose_exp', 'Ethanol_exp', 'O2_exp'}), sdFile, 'Sheet', 'Overflow_Exp');
writetable(table(simSw.glc(:), simSw.byp(:), ...
    'VariableNames', {'GlucoseUptake_sim', 'Ethanol_sim'}), sdFile, 'Sheet', 'Switch_Sim');
writetable(table(expChm.glc(:), expChm.etoh(:), ...
    'VariableNames', {'GlucoseUptake_chm', 'Ethanol_chm'}), sdFile, 'Sheet', 'Switch_Exp_Chemostat');
writetable(table(expBch.glc(:), expBch.etoh(:), ...
    'VariableNames', {'GlucoseUptake_bch', 'Ethanol_bch'}), sdFile, 'Sheet', 'Switch_Exp_Batch');
writetable(table(xk(:), fk(:), 'VariableNames', {'kcat_s_1', 'CDF'}), sdFile, 'Sheet', 'kcat_CDF');

results = struct('fvaCond', fvaCond, 'fvaTabEC', fvaTabEC, 'fvaTabGEM', fvaTabGEM, ...
                 'simOv', simOv, 'simSw', simSw, 'kcats', kcats, ...
                 'medGEM', medG, 'medEC', medEC, 'medKcat', medK);

outInfo = what(outDir);
if ~isempty(outInfo), absPath = outInfo.path; else, absPath = outDir; end
fprintf('\n=== [S. cerevisiae] Summary statistics ===\n');
fprintf('  FVA Median  : Yeast = %.4g, ecYeast = %.4g mmol/gDCW/h\n', medG, medEC);
fprintf('  Overflow    : mu_crit = %.3f h^-1\n', simOv.muCrit);
fprintf('  kcat Median : %.4g s^-1 (n = %d)\n', medK, numel(kcats));
fprintf('  Output directory: %s\n', absPath);
end

% Local RAVEN and ECOMAP helpers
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

function tf = isForwardUptake(~, rxnId)
% Only explicit _REV IDs use forward uptake. Standard exchanges use negative lower bounds.
tf = endsWith(rxnId, '_REV');
end

function fvaCond = resolveCommonFvaCondition(ecModel, cfg)
% Set identical FVA bounds for both models
if strcmp(cfg.fvaGlcMode, 'ecMaxGrowth')
    m = ecModel;
    m.c(:) = 0;
    if cfg.glcIsRev
        m = setParam(m, 'lb', cfg.glcRxn, 0);
        m = setParam(m, 'ub', cfg.glcRxn, 1000);
    else
        m = setParam(m, 'lb', cfg.glcRxn, -1000);
    end
    if cfg.o2IsRev
        m = setParam(m, 'lb', cfg.o2Rxn, 0);
        m = setParam(m, 'ub', cfg.o2Rxn, 1000);
    else
        m = setParam(m, 'lb', cfg.o2Rxn, -1000);
    end
    m = setParam(m, 'obj', cfg.bioRxn, 1);
    sol = solveLP(m, 1); % pFBA estimates maximum growth and the corresponding minimum glucose requirement
    if isempty(sol.x)
        error('Cannot determine maximum ecModel growth. Check the medium and prot_pool_exchange bounds.');
    end
    idxBio  = find(strcmp(m.rxns, cfg.bioRxn), 1);
    idxGlc  = find(strcmp(m.rxns, cfg.glcRxn), 1);
    muMaxEC = sol.x(idxBio);
    qGlcEC  = abs(sol.x(idxGlc));

    fvaCond.mode   = 'lbBio';
    fvaCond.muVal  = cfg.fvaGrowthFrac * muMaxEC;
    fvaCond.glcMax = 1.01 * qGlcEC; % Allow a 1% numerical tolerance and use the same external bounds for both models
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

% Apply the same glucose, oxygen and growth bounds to both models
if ~isempty(o2Rxn)
    if isForwardUptake(m, o2Rxn)
        m = setParam(m, 'lb', o2Rxn, 0);
        m = setParam(m, 'ub', o2Rxn, 1000);
    else
        m = setParam(m, 'lb', o2Rxn, -1000);
    end
end

if glcIsRev
    m = setParam(m, 'lb', glcRxn, 0);
    m = setParam(m, 'ub', glcRxn, fvaCond.glcMax);
else
    m = setParam(m, 'lb', glcRxn, -fvaCond.glcMax);
end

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

    % Check Gurobi feasibility once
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
% Stage 2. Growth scan and parsimonious flux estimates
muList = cfg.muGrid(:);
n      = numel(muList);
glc    = nan(n,1); byp = nan(n,1); o2 = nan(n,1);
bypRxn = cfg.(bypField);
idxGlc = find(strcmp(ecModel.rxns, cfg.glcRxn), 1);
idxByp = find(strcmp(ecModel.rxns, bypRxn), 1);
idxO2  = find(strcmp(ecModel.rxns, cfg.o2Rxn),  1);

mBase = ecModel;
if cfg.glcIsRev
    mBase = setParam(mBase, 'lb', cfg.glcRxn, 0);
    mBase = setParam(mBase, 'ub', cfg.glcRxn, 1000);
else
    mBase = setParam(mBase, 'lb', cfg.glcRxn, -1000);
end
if cfg.o2IsRev
    mBase = setParam(mBase, 'lb', cfg.o2Rxn, 0);
    mBase = setParam(mBase, 'ub', cfg.o2Rxn, 1000);
else
    mBase = setParam(mBase, 'lb', cfg.o2Rxn, -1000);
end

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
fprintf('  -> Valid overflow points %d / %d, mu_crit = %.3f h^-1\n', ...
    numel(sim.mu), n, sim.muCrit);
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
if cfg.o2IsRev
    mBase = setParam(mBase, 'lb', cfg.o2Rxn, 0);
    mBase = setParam(mBase, 'ub', cfg.o2Rxn, 1000);
else
    mBase = setParam(mBase, 'lb', cfg.o2Rxn, -1000);
end
mBase.c(:) = 0;
mBase = setParam(mBase, 'obj', cfg.bioRxn, 1);

for i = 1:n
    if cfg.glcIsRev
        m = setParam(mBase, 'lb', cfg.glcRxn, 0);
        m = setParam(m,     'ub', cfg.glcRxn, gList(i));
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

function [chm, bch] = loadChenSwitchData_Yeast(excelPath)
if exist(excelPath, 'file')
    try
        sheets = sheetnames(excelPath);
        idx = find(contains(lower(sheets), 'yeast'), 1);
        if ~isempty(idx)
            T = readtable(excelPath, 'Sheet', sheets{idx});
            vars = lower(T.Properties.VariableNames);
            if any(contains(vars, 'chm')) && any(contains(vars, 'bch'))
                chm.glc  = rmmissing(T{:, find(contains(vars,'chm') & contains(vars,'glc'), 1)});
                chm.etoh = rmmissing(T{:, find(contains(vars,'chm') & contains(vars,'eth'), 1)});
                bch.glc  = rmmissing(T{:, find(contains(vars,'bch') & contains(vars,'glc'), 1)});
                bch.etoh = rmmissing(T{:, find(contains(vars,'bch') & contains(vars,'eth'), 1)});
                fprintf('  -> Loaded S. cerevisiae data from %s [%s] (Yu Chen)\n', excelPath, sheets{idx});
                return;
            end
        end
    catch ME
        warning('Could not read %s (%s). Using built-in data.', excelPath, ME.message);
    end
end
chm.glc  = [0.32, 0.58, 1.08, 1.65, 2.28, 2.82, 3.40, 4.65, 5.45, 7.60, 8.15, 8.30, 10.25, 13.10];
chm.etoh = [0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.13, 3.30, 4.35, 8.80, 7.20, 6.80, 15.00, 12.50];
bch.glc  = [19.55, 19.85, 22.30];
bch.etoh = [30.50, 29.60, 36.10];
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