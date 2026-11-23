%% Question 2: paired calibration-target and aggregation-method evaluation.
% The E. coli legacy bank currently has JA/JB fields but lacks 15 of the
% 16 unsuffixed fields. Until a separate legacy bank is supplied, JA is the
% explicit representative of the original default aggregation. The two
% CompareGroup values must never be pooled in a downstream paired analysis.
% This folder also has flux_VS_carbon.mlx; MATLAB run() may select the mlx.
% Execute the identical run_Q2_evaluation.m entry point instead:
% Normal run: setup; run('projects/Overall_Analysis/flux_VS_carbon/run_Q2_evaluation.m')
% Quick check: setup; q2SmokeMode = true; run('projects/Overall_Analysis/flux_VS_carbon/run_Q2_evaluation.m')
% A smoke run writes Q2_smoke_* files and a separate checkpoint.

if ~exist('forceRerun', 'var'), forceRerun = false; end
if ~exist('q2SmokeMode', 'var'), q2SmokeMode = false; end
assert(isscalar(forceRerun) && islogical(logical(forceRerun)), ...
    'Q2:InvalidOption', 'forceRerun must be a scalar logical.');
assert(isscalar(q2SmokeMode) && islogical(logical(q2SmokeMode)), ...
    'Q2:InvalidOption', 'q2SmokeMode must be a scalar logical.');

root = findECOMAProot;
outputDir = fullfile(root, 'projects', 'Overall_Analysis', 'flux_VS_carbon');
species = ["E. coli", "S. cerevisiae", "C. glutamicum"];
project = ["eciML1515", "ecYeast", "eciCW773"];
org = {'Escherichia coli', 'Saccharomyces cerevisiae', ...
    'Corynebacterium glutamicum'};
bio = {'biomass', 'r_2111', 'CG_biomass_cgl_ATCC13032'};
carbonSource = {'EX_glc__D_e', 'r_1714', 'EX_glc_e'};
combos = {["ABC_S", "ABC_SM", "ABC_SF", "ABC_SMF"], ...
    ["ABC_S", "ABC_SM", "ABC_SF", "ABC_SMF"], ...
    ["ABC_S", "ABC_SM"]};
starts = ["mSA", "sSA"];
targets = ["flux", "carbon"];
splits = ["Train", "Test"];
evalModes = ["flux", "carbon"];

% Strict input check before any model evaluation or output mutation.
for s = 1:3
    dataDir = fullfile(root, 'projects', char(project(s)), 'calibration', 'data');
    trainS = readtable(fullfile(dataDir, 'BayesianGrowthRates.tsv'), ...
        'FileType', 'text', 'ReadRowNames', true);
    testS = readtable(fullfile(dataDir, 'test_BayesianGrowthRates.tsv'), ...
        'FileType', 'text', 'ReadRowNames', true);
    assert(isequal(trainS.Properties.VariableNames, testS.Properties.VariableNames), ...
        'Q2:SchemaMismatch', 'Train/Test S columns differ for %s.', species(s));
    for i = 1:height(testS)
        for j = 1:height(trainS)
            assert(~isequaln(table2cell(testS(i,:)), table2cell(trainS(j,:))), ...
                'Q2:DataLeakage', 'Exact Train/Test S row overlap for %s (%d,%d).', ...
                species(s), j, i);
        end
    end
    fprintf('[Q2] %s: Train S=%d, Test S=%d; exact overlap=0\n', ...
        species(s), height(trainS), height(testS));
end

modelDir = fullfile(root, 'projects', 'eciML1515', 'models');
p1 = load(fullfile(modelDir, 'eciML1515_models_part1.mat'), 'models_part1');
p2 = load(fullfile(modelDir, 'eciML1515_models_part2.mat'), 'models_part2');
modelBanks = cell(1, 3);
modelBanks{1} = p1.models_part1;
for f = fieldnames(p2.models_part2)'
    assert(~isfield(modelBanks{1}, f{1}), 'Q2:DuplicateModel', ...
        'Duplicate E. coli model field: %s', f{1});
    modelBanks{1}.(f{1}) = p2.models_part2.(f{1});
end
y = load(fullfile(root, 'projects', 'ecYeast', 'models', 'ecYeast_models.mat'), ...
    'ecYeast_models');
c = load(fullfile(root, 'projects', 'eciCW773', 'models', 'eciCW773_models.mat'), ...
    'eciCW773_models');
modelBanks{2} = y.ecYeast_models;
modelBanks{3} = c.eciCW773_models;

% Build and validate both cohorts before starting any LP solves.
specs = struct('CompareGroup', {}, 'SpeciesIndex', {}, 'StartModel', {}, ...
    'TrainCombo', {}, 'CalibTarget', {}, 'CalibAgg', {}, 'ModelName', {});
for s = 1:3
    for start = starts
        for combo = combos{s}
            for target = targets
                base = start + "_" + combo + "_" + target;
                if s == 1
                    % Explicit JA representative; never silently relabel JB.
                    name = base + "_JA";
                else
                    name = base;
                end
                specs(end+1) = q2Spec("Q2_CalibTarget", s, start, combo, ...
                    target, "JA", name); %#ok<SAGROW>
                if s == 1
                    for agg = ["JA", "JB"]
                        specs(end+1) = q2Spec("Q2_AggMethod", s, start, combo, ...
                            target, agg, base + "_" + agg); %#ok<SAGROW>
                    end
                end
            end
        end
    end
end
fprintf('[Q2] Model specifications: total=%d, target=%d, aggregation=%d\n', ...
    numel(specs), sum([specs.CompareGroup] == "Q2_CalibTarget"), ...
    sum([specs.CompareGroup] == "Q2_AggMethod"));
assert(sum([specs.CompareGroup] == "Q2_CalibTarget") == 40, ...
    'Q2:ModelCount', 'Expected 40 calibration-target model specifications.');
assert(sum([specs.CompareGroup] == "Q2_AggMethod") == 32, ...
    'Q2:ModelCount', 'Expected 32 E. coli JA/JB model specifications.');
for z = 1:numel(specs)
    sp = specs(z);
    assert(~endsWith(sp.ModelName, '_GAUKS'), 'Q2:GAUKSModel', ...
        'GAUKS model selected: %s', sp.ModelName);
    assert(isfield(modelBanks{sp.SpeciesIndex}, char(sp.ModelName)), ...
        'Q2:MissingModel', 'Missing model field %s in %s bank.', ...
        sp.ModelName, species(sp.SpeciesIndex));
end

if q2SmokeMode
    % Two distinct calibration targets for one E. coli ABC_S model pair.
    specs = specs([1, 4]);
    fprintf('[Q2] SMOKE MODE: evaluating two model specifications only.\n');
    fileStem = 'Q2_smoke_raw_metrics';
    checkpointFile = fullfile(outputDir, 'Q2_smoke_checkpoint.mat');
else
    fileStem = 'Q2_raw_metrics';
    checkpointFile = fullfile(outputDir, 'Q2_checkpoint.mat');
end
checkpointVersion = "Q2-v3-species-aware-checkpoint";
results = table();
completedKeys = strings(0, 1);
if ~forceRerun && isfile(checkpointFile)
    saved = load(checkpointFile, 'results', 'completedKeys', 'checkpointVersion');
    assert(isfield(saved, 'checkpointVersion') && ...
        any(saved.checkpointVersion == ["Q2-v2-split-agg-diagnostics", checkpointVersion]), ...
        'Q2:StaleCheckpoint', ...
        'Checkpoint schema changed. Set forceRerun=true to start over.');
    results = saved.results;
    % Derive completion from saved rows. The v2 keys omitted Species and
    % falsely marked C. glutamicum models cached after yeast completed.
    if ~isempty(results)
        rowKeys = results.CompareGroup + "|" + results.Species + "|" + ...
            results.ModelName;
        completedKeys = unique(rowKeys, 'stable');
        for key = completedKeys'
            assert(sum(rowKeys == key) == 4, 'Q2:PartialCheckpoint', ...
                'Checkpoint has an incomplete or duplicated specification: %s', key);
        end
    end
    fprintf('[Q2] Resuming %d completed model specifications from %s\n', ...
        numel(completedKeys), checkpointFile);
end
for z = 1:numel(specs)
    sp = specs(z);
    specKey = sp.CompareGroup + "|" + species(sp.SpeciesIndex) + "|" + ...
        sp.ModelName;
    if any(completedKeys == specKey)
        fprintf('[Q2 %d/%d] Cached: %s | %s | %s\n', z, numel(specs), ...
            sp.CompareGroup, species(sp.SpeciesIndex), sp.ModelName);
        continue;
    end
    s = sp.SpeciesIndex;
    model = modelBanks{s}.(char(sp.ModelName));
    dataDir = fullfile(root, 'projects', char(project(s)), 'calibration', 'data');
    for split = splits
        for evalMode = evalModes
            fprintf('[Q2 %d/%d] %s | %s | %s | %s\n', z, numel(specs), ...
                species(s), sp.ModelName, split, evalMode);
            useF = (s ~= 3 && split == "Train") || ...
                (s == 1 && split == "Test");
            useM = split == "Train";
            score = calculateCalibrationRMSE(model, true, useM, useF, ...
                bio{s}, carbonSource{s}, dataDir, org{s}, model.type, ...
                evalMode, [], split);
            components = calculateCalibrationRMSEComponents(model, ...
                bio{s}, carbonSource{s}, dataDir, org{s}, model.type, ...
                evalMode, [], split, score);
            values = [score.rmseConstraint, score.rmseUnconstrained, score.rmse13C];
            weights = [score.nSRows, score.nMRows, score.nFValid];
            included = ~isnan(values) & weights > 0;
            totalJA = NaN; totalJB = NaN;
            if split == "Train" && any(included)
                totalJA = sum(values(included).*weights(included))/sum(weights(included));
                totalJB = mean(values(included));
                assert(q2SameOrNaN(score.rmseTotal, totalJA), ...
                    'Q2:AggregationMismatch', 'JA total mismatch for %s.', sp.ModelName);
            end
            % Test totals are deliberately undefined in the main table.
            if split == "Test", included(:) = false; end
            reasons = strings(0, 1);
            if score.sPenalty999, reasons(end+1) = "S_LP_failure"; end %#ok<SAGROW>
            if score.mPenalty999, reasons(end+1) = "M_LP_failure"; end %#ok<SAGROW>
            if score.nFPenalty999 > 0
                reasons(end+1) = "F_999_conditions=" + score.nFPenalty999; %#ok<SAGROW>
            end
            if score.nSFeasible < score.nSRows
                reasons(end+1) = "S_feasible=" + score.nSFeasible + "/" + score.nSRows; %#ok<SAGROW>
            end
            if split == "Test"
                reasons(end+1) = "M_no_independent_test"; %#ok<SAGROW>
                if s ~= 1, reasons(end+1) = "F_no_independent_test"; end %#ok<SAGROW>
            elseif s == 3
                reasons(end+1) = "F_not_available_for_species"; %#ok<SAGROW>
            end
            if useF && score.nFValid == 0
                reasons(end+1) = "F_no_nonNaN_conditions"; %#ok<SAGROW>
            end
            row = struct( ...
                'CompareGroup', sp.CompareGroup, 'Species', species(s), ...
                'StartModel', sp.StartModel, 'TrainCombo', sp.TrainCombo, ...
                'CalibTarget', sp.CalibTarget, 'CalibAgg', sp.CalibAgg, ...
                'ModelName', sp.ModelName, 'Split', split, 'EvalMode', evalMode, ...
                'RMSE_Growth', components.rmseGrowth, ...
                'RMSE_ExchangeFlux', components.rmseExchangeFlux, ...
                'RMSE_S', score.rmseConstraint, 'RMSE_M', score.rmseUnconstrained, ...
                'RMSE_F', score.rmse13C, 'RMSE_Total_JA', totalJA, ...
                'RMSE_Total_JB', totalJB, 'n_S_rows', score.nSRows, ...
                'n_M_rows', score.nMRows, 'n_F_valid', score.nFValid, ...
                'in_Total_S', double(included(1)), ...
                'in_Total_M', double(included(2)), ...
                'in_Total_F', double(included(3)), ...
                'n_S_feasible', score.nSFeasible, ...
                'n_F_penalty_999', score.nFPenalty999, ...
                'has_penalty_999', logical(score.sPenalty999 || ...
                    score.mPenalty999 || score.nFPenalty999 > 0 || ...
                    components.rmseGrowth == 999 || components.rmseExchangeFlux == 999), ...
                'fail_reason', strjoin(reasons, ';'));
            if isempty(results), results = struct2table(row);
            else, results = [results; struct2table(row)]; end %#ok<AGROW>
        end
    end
    completedKeys(end+1,1) = specKey;
    save(checkpointFile, 'results', 'completedKeys', 'checkpointVersion', '-v7.3');
    fprintf('[Q2] Saved checkpoint %d/%d: %s\n', z, numel(specs), sp.ModelName);
end

assert(height(results) == numel(specs)*4, 'Q2:ResultCount', ...
    'Expected one Train/Test x flux/carbon row for every specification.');
qc = q2QualityChecks(results);
fprintf('\n[Q2] QC summary:\n');
disp(qc);
writetable(results, fullfile(outputDir, [fileStem '.csv']));
xlsx = fullfile(outputDir, [fileStem '.xlsx']);
if isfile(xlsx), delete(xlsx); end
writetable(results, xlsx, 'Sheet', 'AllResults');
writetable(results(results.CompareGroup == "Q2_CalibTarget" & ...
    results.Split == "Train", :), xlsx, 'Sheet', 'Train_CalibTarget');
writetable(results(results.CompareGroup == "Q2_CalibTarget" & ...
    results.Split == "Test", :), xlsx, 'Sheet', 'Test_CalibTarget');
writetable(results(results.CompareGroup == "Q2_AggMethod", :), ...
    xlsx, 'Sheet', 'Ecoli_JA_vs_JB');
writetable(qc, xlsx, 'Sheet', 'QC_Summary');
fprintf('[Q2] Wrote %d rows to %s\n', height(results), outputDir);

function sp = q2Spec(group, s, start, combo, target, agg, name)
sp = struct('CompareGroup', string(group), 'SpeciesIndex', s, ...
    'StartModel', string(start), 'TrainCombo', string(combo), ...
    'CalibTarget', string("FluxCal"), 'CalibAgg', string(agg), ...
    'ModelName', string(name));
if target == "carbon", sp.CalibTarget = "CarbonCal"; end
end

function yes = q2SameOrNaN(a, b)
yes = (isnan(a) && isnan(b)) || ...
    (isfinite(a) && isfinite(b) && abs(a-b) <= 1e-9*max(1,abs(a)));
end

function qc = q2QualityChecks(T)
bad = T.has_penalty_999 | T.n_F_penalty_999 > 0 | ...
    T.n_S_feasible < T.n_S_rows;
fprintf('[Q2 QC] Penalty or S infeasibility: %d rows\n', sum(bad));
disp(T(bad, {'CompareGroup','Species','ModelName','Split','EvalMode', ...
    'n_S_rows','n_S_feasible','has_penalty_999','fail_reason'}));

metricNames = ["RMSE_Growth","RMSE_ExchangeFlux","RMSE_S", ...
    "RMSE_M","RMSE_F","RMSE_Total_JA","RMSE_Total_JB"];
zeroCount = 0;
for name = metricNames
    hits = T.(char(name)) == 0;
    if any(hits)
        fprintf('[Q2 QC] Zero RMSE: %s, %d rows (log2 undefined)\n', name, sum(hits));
        disp(T(hits, {'CompareGroup','Species','ModelName','Split','EvalMode'}));
    end
    zeroCount = zeroCount + sum(hits);
end

% Carbon weighting may change a single model's absolute RMSE. Compare
% paired-model LFCs across evaluation modes instead.
lfcFailures = 0;
for i = 1:height(T)
    if T.CalibTarget(i) ~= "CarbonCal" || T.EvalMode(i) ~= "flux"
        continue;
    end
    same = T.CompareGroup == T.CompareGroup(i) & ...
        T.Species == T.Species(i) & T.StartModel == T.StartModel(i) & ...
        T.TrainCombo == T.TrainCombo(i) & T.CalibAgg == T.CalibAgg(i) & ...
        T.Split == T.Split(i);
    cCarbon = find(same & T.CalibTarget == "CarbonCal" & T.EvalMode == "carbon");
    fFlux = find(same & T.CalibTarget == "FluxCal" & T.EvalMode == "flux");
    fCarbon = find(same & T.CalibTarget == "FluxCal" & T.EvalMode == "carbon");
    assert(numel(cCarbon)==1 && numel(fFlux)==1 && numel(fCarbon)==1, ...
        'Q2:MissingPair', 'Incomplete FluxCal/CarbonCal evaluation pair.');
    for name = ["RMSE_Growth", "RMSE_M"]
        metric = T.(char(name));
        v = metric([i,cCarbon,fFlux,fCarbon]);
        if all(isfinite(v) & v > 0)
            lfcFlux = log2(v(1)/v(3));
            lfcCarbon = log2(v(2)/v(4));
            if abs(lfcFlux-lfcCarbon) > 1e-6
                lfcFailures = lfcFailures + 1;
                warning('Q2:LFCInvariant', '%s LFC differs by evaluation mode: %s | %s | %s', ...
                    name, T.Species(i), T.ModelName(i), T.Split(i));
            end
        end
    end
end

% ABC_S has only one calibration dataset; JA and JB should coincide apart
% from optimizer randomness or model-version differences.
singleDatasetWarnings = 0;
A = T(T.CompareGroup == "Q2_AggMethod" & T.TrainCombo == "ABC_S", :);
for i = 1:height(A)
    if A.CalibAgg(i) ~= "JA", continue; end
    hit = A.StartModel == A.StartModel(i) & A.CalibTarget == A.CalibTarget(i) & ...
        A.Split == A.Split(i) & A.EvalMode == A.EvalMode(i) & A.CalibAgg == "JB";
    assert(sum(hit) == 1, 'Q2:MissingPair', 'Missing E. coli ABC_S JB pair.');
    j = find(hit);
    for name = ["RMSE_Growth","RMSE_ExchangeFlux","RMSE_S","RMSE_M","RMSE_F"]
        metric = A.(char(name));
        x = metric(i); y = metric(j);
        if isfinite(x) && isfinite(y) && abs(x-y) > 0.01*max([1e-9,abs(x),abs(y)])
            singleDatasetWarnings = singleDatasetWarnings + 1;
            warning('Q2:ABCSMismatch', 'ABC_S JA/JB differs >1%%: %s | %s | %s | %s | %s', ...
                name, A.StartModel(i), A.CalibTarget(i), A.Split(i), A.EvalMode(i));
        end
    end
end

qc = table(["Rows";"PenaltyOrInfeasible";"ZeroRMSE"; ...
    "LFCInvariantWarnings";"ABCS_JA_JB_Warnings"], ...
    [height(T);sum(bad);zeroCount;lfcFailures;singleDatasetWarnings], ...
    repmat("", 5, 1), 'VariableNames', {'Check','Count','Details'});
for i = find(bad)'
    detail = T.CompareGroup(i) + " | " + T.Species(i) + " | " + ...
        T.ModelName(i) + " | " + T.Split(i) + " | " + T.EvalMode(i) + ...
        " | " + T.fail_reason(i);
    qc = [qc; table("PenaltyOrInfeasibleDetail", 1, detail, ...
        'VariableNames', qc.Properties.VariableNames)]; %#ok<AGROW>
end
for name = metricNames
    metric = T.(char(name));
    for i = find(metric == 0)'
        detail = name + " | " + T.CompareGroup(i) + " | " + T.Species(i) + ...
            " | " + T.ModelName(i) + " | " + T.Split(i) + " | " + T.EvalMode(i);
        qc = [qc; table("ZeroRMSEDetail", 1, detail, ...
            'VariableNames', qc.Properties.VariableNames)]; %#ok<AGROW>
    end
end
end