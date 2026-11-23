function [T_sum, T_max, T_con, T_c13] = eval_Q4_order_permutation(outXlsx)
%EVAL_Q4_ORDER_PERMUTATION Evaluate the ten saved Q4 A-E models.
%   eval_Q4_order_permutation writes Q4_Order_Permutation_Results.xlsx next
%   to this file. Pass an output path to write the workbook elsewhere.
%   M uses the aerobic calibration targets. S and F use held-out data.
%   Score a split on the conditions solved by all five arms of a species.
%   Counts and failure rates include all conditions in the split.

workDir = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(fileparts(workDir)));
assert(isfile(fullfile(root, 'setup.m')), 'ECOMAP setup.m is missing under %s.', root);
if nargin < 1 || isempty(outXlsx)
    outXlsx = fullfile(workDir, 'Q4_Order_Permutation_Results.xlsx');
end
outXlsx = char(outXlsx);
[outDir, ~, ext] = fileparts(outXlsx);
assert(strcmpi(ext, '.xlsx'), 'The output path must end in .xlsx.');
if isempty(outDir), outDir = pwd; end
assert(isfolder(outDir), 'The workbook output directory does not exist: %s', outDir);

originalPath = path;
restorePath = onCleanup(@() path(originalPath)); %#ok<NASGU>
addpath(root);
environment = setup;
assert(environment.dependencies.solveLP, 'Add the RAVEN toolbox and its LP solver to the MATLAB path.');

speciesList = ["eciML1515", "ecYeast"];
codes = ["A"; "B"; "C"; "D"; "E"];
workflows = ["mSA -> ABC_S"; "mSA -> ABC_S -> GAUKS"; "mSA -> GAUKS -> ABC_S"; ...
    "mSA -> GAUKS -> ABC_S -> GAUKS"; "mSA -> GAUKS"];
suffixes = ["mSA_ABC_S"; "B"; "mSA_GAUKS_ABC_S"; "D"; "E"];

summary = cell(size(speciesList));
maxDetails = cell(size(speciesList));
constrainedDetails = cell(size(speciesList));
fluxDetails = cell(size(speciesList));
for s = 1:numel(speciesList)
    sp = speciesList(s);
    projectDir = fullfile(root, 'projects', sp);
    addpath(projectDir);
    manager = feval(char(sp + "ParameterManagement"));
    params = manager.params;
    rmpath(projectDir);
    dataDir = fullfile(projectDir, 'calibration', 'data');
    growth = readGrowthData(dataDir, 'UnconstrainedMaxGrowth.tsv', params.bioRxn);
    growth = growth(strcmpi(growth.OxAvail, 'aerobic') & ...
        isfinite(growth.(params.bioRxn)) & growth.(params.bioRxn) > 0, :);
    assert(~isempty(growth), 'No valid aerobic M conditions for %s.', sp);
    test = readGrowthData(dataDir, 'test_BayesianGrowthRates.tsv', params.bioRxn);
    if any(ismember(lower(string(test.OxAvail)), ["anaerobic", "limited"]))
        assert(exist('changeRxnBounds', 'file') == 2 || sp == "eciML1515", ...
            'COBRA changeRxnBounds is needed for oxygen-limited yeast conditions.');
    end
    flux = struct('conditions', {{}});
    if sp == "eciML1515"
        c13Path = fullfile(dataDir, 'test_13CFluxdata.tsv');
        assert(isfile(c13Path), 'Missing held-out 13C data: %s', c13Path);
        flux = load13CData(c13Path);
        assert(~isempty(flux.conditions), 'No held-out 13C conditions in %s.', c13Path);
    end

    n = numel(codes);
    mPred = nan(height(growth), n);
    mUptake = nan(size(mPred));
    sPred = nan(height(test), 9, n);
    fError = nan(numel(flux.conditions), n);
    fMatches = zeros(size(fError));
    metadata = cell(n, 1);
    files = sp + "_" + suffixes + ".mat";
    for i = 1:n
        file = fullfile(workDir, files(i));
        assert(isfile(file), 'Missing %s arm %s model: %s', sp, codes(i), file);
        saved = load(file, 'ecModel', 'metadata');
        model = saved.ecModel;
        metadata{i} = saved.metadata;
        fprintf('[%s %s] %s\n', sp, codes(i), files(i));
        [mPred(:, i), mUptake(:, i)] = evalOpen(model, growth, params.bioRxn);
        [sExp, sPred(:, :, i)] = evalConstrained(model, test, params);

        if sp == "eciML1515"
            model = UpdateSmatrix(model);
            if i == 1
                map = buildC13ReactionMap(flux, addCarbonNum(model, params.bioRxn));
                fluxRxns = model.rxns;
            end
            assert(isequal(fluxRxns, model.rxns), ...
                'The 13C reaction order differs for %s arm %s.', sp, codes(i));
            [fError(:, i), fMatches(:, i)] = evalFlux(model, flux, map, params);
        end
    end

    mOK = isfinite(mPred);
    sOK = reshape(isfinite(sPred(:, 2, :)), height(test), n);
    fOK = isfinite(fError);
    mCommon = all(mOK, 2);
    sCommon = all(sOK, 2);
    fCommon = all(fOK, 2);
    mResidual = mPred - growth.(params.bioRxn);
    omega = abs(mResidual) ./ growth.(params.bioRxn);

    [spM, codeM, workflowM] = conditionLabels(sp, codes, workflows, height(growth));
    maxDetails{s} = table(spM, codeM, workflowM, ...
        repmat(string(growth.Properties.RowNames), n, 1), repmat(string(growth.Substrate), n, 1), ...
        repmat(growth.(params.bioRxn), n, 1), mPred(:), omega(:), mUptake(:), ...
        mOK(:), repmat(mCommon, n, 1), 'VariableNames', ...
        {'Species','OrderCode','Workflow','Condition','Substrate','Mu_Exp','Mu_Pred', ...
         'Omega','Uptake_q','Feasible','InCommonSet'});

    [spS, codeS, workflowS] = conditionLabels(sp, codes, workflows, height(test));
    [spF, codeF, workflowF] = conditionLabels(sp, codes, workflows, numel(flux.conditions));
    residual = sPred - sExp;
    exchange = residual(:, 3:9, :);
    conditionExchange = reshape(sqrt(mean(exchange.^2, 2, 'omitnan')), height(test), n);
    constrainedDetails{s} = table(spS, codeS, workflowS, ...
        repmat(string(test.Properties.RowNames), n, 1), repmat(string(test.Substrate), n, 1), ...
        repmat(sExp(:, 2), n, 1), reshape(sPred(:, 2, :), [], 1), conditionExchange(:), ...
        sOK(:), repmat(sCommon, n, 1), 'VariableNames', ...
        {'Species','OrderCode','Workflow','Condition','Substrate','Mu_Exp','Mu_Pred', ...
         'Cond_Exch_RMSE','Feasible','InCommonSet'});
    fluxDetails{s} = table(spF, codeF, workflowF, repmat(string(flux.conditions(:)), n, 1), ...
        fError(:), fMatches(:), fOK(:), repmat(fCommon, n, 1), ...
        'VariableNames', {'Species','OrderCode','Workflow','Condition','C13_RMSE', ...
                          'Matched_Reactions','Feasible','InCommonSet'});

    M_Feas = sum(mOK, 1).';
    S_Feas = sum(sOK, 1).';
    F_Feas = sum(fOK, 1).';
    M_Total = repmat(height(growth), n, 1);
    S_Total = repmat(height(test), n, 1);
    F_Total = repmat(numel(flux.conditions), n, 1);
    Overall_Feas_Pct = 100 * (M_Feas + S_Feas + F_Feas) ./ (M_Total + S_Total + F_Total);
    MaxMu_RMSE = sqrt(mean(mResidual(mCommon, :).^2, 1)).';
    MaxMu_MedOmega = median(omega(mCommon, :), 1).';
    MaxMu_MeanOmega = mean(omega(mCommon, :), 1).';
    Growth_Te_RMSE = reshape(sqrt(mean(residual(sCommon, 2, :).^2, 1, 'omitnan')), n, 1);
    exchange = reshape(exchange(sCommon, :, :), nnz(sCommon) * size(exchange, 2), n);
    Exchange_Te_RMSE = sqrt(mean(exchange.^2, 1, 'omitnan')).';
    C13_Te_RMSE = mean(fError(fCommon, :), 1).';

    T = table(repmat(sp, n, 1), codes, workflows, MaxMu_RMSE, MaxMu_MedOmega, ...
        MaxMu_MeanOmega, Growth_Te_RMSE, Exchange_Te_RMSE, C13_Te_RMSE, ...
        M_Feas, M_Total, S_Feas, S_Total, F_Feas, F_Total, Overall_Feas_Pct, ...
        'VariableNames', {'Species','OrderCode','Workflow','MaxMu_RMSE','MaxMu_MedOmega', ...
        'MaxMu_MeanOmega','Growth_Te_RMSE','Exchange_Te_RMSE','C13_Te_RMSE', ...
        'M_Feas','M_Total','S_Feas','S_Total','F_Feas','F_Total','Overall_Feas_Pct'});
    T.Rel_MaxMu = relativeToB(MaxMu_RMSE, codes);
    T.Rel_Growth = relativeToB(Growth_Te_RMSE, codes);
    T.Rel_Exchange = relativeToB(Exchange_Te_RMSE, codes);
    T.Rel_C13 = relativeToB(C13_Te_RMSE, codes);
    T.Model_File = files;
    T.M_Common = repmat(nnz(mCommon), n, 1);
    T.S_Common = repmat(nnz(sCommon), n, 1);
    T.F_Common = repmat(nnz(fCommon), n, 1);
    T.M_Failed = M_Total - M_Feas;
    T.S_Failed = S_Total - S_Feas;
    T.F_Failed = F_Total - F_Feas;
    T.Overall_Fail_Pct = 100 - Overall_Feas_Pct;
    summary{s} = [T, calibrationAudit(workDir, sp, metadata)];
end

T_sum = vertcat(summary{:});
T_max = vertcat(maxDetails{:});
T_con = vertcat(constrainedDetails{:});
T_c13 = vertcat(fluxDetails{:});

temporary = [tempname(outDir) '.xlsx'];
removeTemporary = onCleanup(@() deleteTemporary(temporary)); %#ok<NASGU>
writetable(T_sum, temporary, 'Sheet', 'Summary_Metrics');
writetable(T_max, temporary, 'Sheet', 'PerCondition_MaxMu');
writetable(T_con, temporary, 'Sheet', 'PerCondition_Constrained');
writetable(T_c13, temporary, 'Sheet', 'PerCondition_C13');
[ok, message] = movefile(temporary, outXlsx, 'f');
assert(ok, 'Could not save %s: %s', outXlsx, message);
fprintf('Saved %s\n', outXlsx);
disp(T_sum(:, {'Species','OrderCode','MaxMu_MeanOmega','Growth_Te_RMSE', ...
    'Exchange_Te_RMSE','C13_Te_RMSE','Overall_Fail_Pct'}));
end

function data = readGrowthData(dataDir, name, bioRxn)
file = fullfile(dataDir, name);
assert(isfile(file), 'Missing required growth data: %s', file);
data = readtable(file, 'FileType', 'text', 'Delimiter', '\t', 'ReadRowNames', true);
required = {'Substrate', 'Uptake', bioRxn, 'OxAvail'};
assert(~isempty(data) && all(ismember(required, data.Properties.VariableNames)), ...
    'Invalid growth data columns or empty table: %s', file);
assert(isequal(data.Properties.VariableNames(1:3), required(1:3)) && ...
    width(data) >= 11 && strcmp(data.Properties.VariableNames{11}, 'OxAvail'), ...
    'Unexpected ECOMAP growth data column order: %s', file);
end

function [prediction, uptake] = evalOpen(model, growth, bioRxn)
rxns = string(model.rxns);
substrates = string(growth.Substrate);
biomass = find(rxns == bioRxn);
assert(isscalar(biomass), 'Expected one biomass reaction %s.', bioRxn);
[found, gates] = ismember(substrates, rxns);
assert(all(found), 'Model lacks M substrate exchanges: %s', strjoin(substrates(~found), ', '));

originalLB = model.lb;
model.lb(ismember(rxns, [substrates; substrates + "_extended"])) = 0;
model.c(:) = 0;
model.c(biomass) = 1;
prediction = nan(height(growth), 1);
uptake = nan(size(prediction));
for i = 1:height(growth)
    trial = model;
    gate = gates(i);
    trial.lb(gate) = -1000;
    trial.ub(gate) = 0;
    ext = rxns == substrates(i) + "_extended";
    trial.lb(ext) = originalLB(ext);
    trial.lb(ext & originalLB == 0) = -1000;
    sol = solveLP(trial);
    if sol.stat == 1 && ~isempty(sol.x)
        prediction(i) = sol.x(biomass);
        uptake(i) = max(0, -sol.x(gate));
    end
end
end

function [observed, predicted] = evalConstrained(model, test, params)
expected = unique([string(test.Substrate); string(test.Properties.VariableNames(3:10)).']);
assert(all(ismember(expected, model.rxns)), 'Model lacks required S exchange or biomass reactions.');
kcats = model.enzymeConstraints.kcat;
args = {params.bioRxn, params.c_source, [], params.org_name, [], 'flux', 'datasetEqual', true};
[~, observed, predicted, audit] = abc_max(model, kcats, test, [], [], 1, 1, 1, args{:});
if audit.nSFeasible == height(test) || audit.nSFeasible == 0, return; end
% A failed condition invalidates batch predictions in abc_max.
for i = 1:height(test)
    [~, ~, predicted(i, :)] = abc_max(model, kcats, test(i, :), [], [], 1, 1, 1, args{:});
end
end

function [errors, matches] = evalFlux(model, flux, map, params)
errors = nan(numel(flux.conditions), 1);
matches = zeros(size(errors));
for i = 1:numel(errors)
    [score, observed, predicted] = rmsecal_13C(model, flux, i, params.bioRxn, ...
        params.c_source, map, 'flux');
    if score ~= 999 && isfinite(score) && ~isempty(predicted) && all(isfinite(predicted))
        errors(i) = score;
        matches(i) = numel(observed);
    end
end
end

function T = calibrationAudit(workDir, species, metadata)
logFile = fullfile(workDir, 'ABC_calibration_records', species + "_ABC_calibration.log");
abcSeconds = NaN;
abcGenerations = NaN;
if isfile(logFile)
    tokens = regexp(fileread(logFile), '\[Result\] Time: ([\d.]+)s', 'tokens');
    if ~isempty(tokens)
        abcGenerations = numel(tokens);
        abcSeconds = sum(cellfun(@(token) str2double(token{1}), tokens));
    end
end
ABC_Generations = [NaN; NaN; abcGenerations; abcGenerations; 0];
ABC_Generation_Sec = [NaN; NaN; abcSeconds; abcSeconds; 0];
GAUKS_First_Sec = [0; metadata{2}.gauksSeconds; repmat(metadata{5}.gauksSeconds, 3, 1)];
GAUKS_Second_Sec = [0; 0; 0; metadata{4}.gauksSeconds; 0];
Measured_AfterSA_Sec = ABC_Generation_Sec + GAUKS_First_Sec + GAUKS_Second_Sec;
GAUKS_Last_Targets = nan(5, 1);
GAUKS_Last_Failed = nan(5, 1);
sources = [2, 5, 4, 5];
for i = 2:5
    audit = metadata{sources(i - 1)}.gauksSummary;
    reached = isfinite(audit.Umin) & ismember(audit.XiStatus, ["Converged", "AlreadyMatched"]);
    GAUKS_Last_Targets(i) = height(audit);
    GAUKS_Last_Failed(i) = nnz(~reached);
end
GAUKS_Last_Fail_Pct = 100 * GAUKS_Last_Failed ./ GAUKS_Last_Targets;
T = table(ABC_Generations, ABC_Generation_Sec, GAUKS_First_Sec, GAUKS_Second_Sec, ...
    Measured_AfterSA_Sec, GAUKS_Last_Targets, GAUKS_Last_Failed, GAUKS_Last_Fail_Pct);
end

function ratio = relativeToB(metric, codes)
baseline = metric(codes == "B");
ratio = nan(size(metric));
if isfinite(baseline) && baseline > 0, ratio = metric / baseline; end
end

function [species, code, workflow] = conditionLabels(sp, codes, workflows, n)
species = repmat(sp, n * numel(codes), 1);
code = repelem(codes, n);
workflow = repelem(workflows, n);
end

function deleteTemporary(file)
if isfile(file), delete(file); end
end
