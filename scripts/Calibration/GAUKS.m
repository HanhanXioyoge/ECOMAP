function [ecModel_aerobic, ecModel_anaerobic, summaryTbl] = GAUKS(ecModel, GEM, bioRxn_GEM, AnaerobicModel, parameters, growthTolerancePct, basalTargetFraction)
% GAUKS: Global Aerobic/Anaerobic Uptake Kinetic Calibration
% This function calibrates Umin and Xi for pre-structured
% exchange reactions (from applySluiceStructure).
%
% IMPORTANT: This function assumes the sluice structure has already been
% applied using applySluiceStructure().
%
% Usage:
%   1. Apply structure BEFORE calibration:
%      [model_sluice, config] = applySluiceStructure(model, ex_rxn_list);
%
%   2. Run Bayesian calibration:
%      finalKcats = bayesianTuning(model_sluice, ...);
%
%   3. Run GAUKS with a selectable growth band (percentage of target Mu):
%      [model_aerobic, ~, summary] = GAUKS(model_sluice, GEM, ...
%          bioRxn_GEM, false, [], 0);
%
% Note: Structure is fixed during calibration, so multiple kcat sets can be
%       applied to the same structured model.

%% 1. Initialization and Parameter Setup
    if nargin < 5 || isempty(parameters), parameters = ParameterManager.getParams(); end
    if nargin < 4 || isempty(AnaerobicModel), AnaerobicModel = false; end
    if nargin < 3 || isempty(bioRxn_GEM), bioRxn_GEM = parameters.bioRxn; end
    if nargin < 6 || isempty(growthTolerancePct), growthTolerancePct = 0; end
    validateattributes(growthTolerancePct, {'numeric'}, ...
        {'scalar', 'real', 'finite', '>=', 0, '<', 100}, mfilename, 'growthTolerancePct');
    % Accept the old 'auto' argument so existing rebuild scripts still call GAUKS.
    % A numeric alpha is no longer supported: Umin always uses the full target.
    if nargin >= 7 && ~isempty(basalTargetFraction) && ...
            ~((ischar(basalTargetFraction) || isstring(basalTargetFraction)) && ...
              isscalar(string(basalTargetFraction)) && ...
              strcmpi(string(basalTargetFraction), "auto"))
        error('GAUKS no longer accepts a numeric alpha; Umin uses the full target growth rate.');
    end

    bioRxn      = parameters.bioRxn;
    basePath    = parameters.calibrationDir;
    prot_pool   = 'prot_pool';
    c_source    = parameters.c_source;
    org_name    = parameters.org_name;
    GEM         = setParam(GEM, 'eq', c_source, 0);

    % Load experimental data
    T = readtable(fullfile(basePath, 'data','UnconstrainedMaxGrowth.tsv'), 'FileType','text','ReadRowNames',true);

    % Initialize Summary Table with new result columns
    summaryTbl = T;
    summaryTbl.Umin           = NaN(height(T), 1);
    summaryTbl.QmaxPre        = NaN(height(T), 1);
    summaryTbl.ExtendedCapacity = repmat(1000, height(T), 1);
    summaryTbl.QmaxStatus     = repmat("NotLimited", height(T), 1);
    summaryTbl.ProteomicCost  = zeros(height(T), 1); % This is the 'xi' value (proteomic cost)
    summaryTbl.Error_Percent  = zeros(height(T), 1);
    summaryTbl.XiStatus       = repmat("NotComputed", height(T), 1);
    summaryTbl.MuMaxOpen      = NaN(height(T), 1);
    % Legacy audit columns retained for existing callers; no basal-only test
    % or alpha fallback is performed.
    summaryTbl.MuMaxAtUmin100 = NaN(height(T), 1);
    summaryTbl.AlphaUsed      = ones(height(T), 1);
    summaryTbl.FallbackTriggered = false(height(T), 1);
    summaryTbl.PredictedMu    = NaN(height(T), 1);

    ex_o2              = T.Properties.VariableNames{9};
    exchange_reactions = T{:,1};
    TargetMu           = T{:,3};
    Oxavail            = T{:,11};

    % Clear carbon source
    idxC = strcmp(ecModel.rxns, c_source);
    if any(idxC), ecModel.lb(idxC) = 0; end

    uniqueExRxns = unique(exchange_reactions);
    ecModel_aerobic = ecModel;
    ecModel_anaerobic = [];

    if AnaerobicModel
        initial_anaerobic = anaerobicModel(ecModel, org_name, ex_o2);
        ecModel_anaerobic = initial_anaerobic;
    end

    %% Pre-check: Verify all conditions for feasibility
    fprintf('[GAUKS] Pre-checking all conditions for feasibility...\n');
    failedConditions = {};

    for i = 1:numel(uniqueExRxns)
        ex_rxn = uniqueExRxns{i};

        % Check aerobic
        idxAeroRows = find(strcmp(Oxavail, 'aerobic') & strcmp(exchange_reactions, ex_rxn));
        if ~isempty(idxAeroRows)
            currentMu = max(TargetMu(idxAeroRows));
            muOpen = probeMuMaxOpen(ecModel, ex_rxn, 'aerobic', bioRxn, ex_o2);
            summaryTbl.MuMaxOpen(idxAeroRows) = muOpen;
            if ~isfinite(muOpen) || muOpen < currentMu - 1e-6
                failedConditions{end+1} = sprintf('%s (aerobic, Mu=%.4f)', ex_rxn, currentMu); %#ok<AGROW>
            end
        end

        % Check anaerobic
        if AnaerobicModel
            idxAnaRows = find(strcmp(Oxavail, 'anaerobic') & strcmp(exchange_reactions, ex_rxn));
            if ~isempty(idxAnaRows)
                mu_anaero = max(TargetMu(idxAnaRows));
                muOpen = probeMuMaxOpen(initial_anaerobic, ex_rxn, ...
                    'anaerobic', bioRxn, ex_o2);
                summaryTbl.MuMaxOpen(idxAnaRows) = muOpen;
                if ~isfinite(muOpen) || muOpen < mu_anaero - 1e-6
                    failedConditions{end+1} = sprintf('%s (anaerobic, Mu=%.4f)', ex_rxn, mu_anaero); %#ok<AGROW>
                end
            end
        end
    end

    % Create a set of failed conditions for quick lookup
    failedSet = {};
    if ~isempty(failedConditions)
        fprintf('[GAUKS] Warning: %d conditions cannot reach target growth; Umin will be set and extended Xi neutralized:\n', numel(failedConditions));
        for i = 1:numel(failedConditions)
            fprintf('  - %s\n', failedConditions{i});
            failedSet{end+1} = failedConditions{i}; %#ok<AGROW>
        end
    else
        fprintf('[GAUKS] All conditions are feasible. Proceeding...\n');
    end

    %% 2. Set full-target Umin and leave extended uptake open
    % Note: Structure is assumed to be pre-applied via applySluiceStructure()
    for i = 1:numel(uniqueExRxns)
        ex_rxn = uniqueExRxns{i};

        % --- Aerobic Branch ---
        idxAeroRows = find(strcmp(Oxavail, 'aerobic') & strcmp(exchange_reactions, ex_rxn));
        if ~isempty(idxAeroRows)
            currentMu = max(TargetMu(idxAeroRows));
            condKey = sprintf('%s (aerobic, Mu=%.4f)', ex_rxn, currentMu);
            fprintf('[GAUKS] Probing Umin: %s (Aerobic)\n', ex_rxn);
            ecModel_aerobic = resetExtendedBranch(ecModel_aerobic, ex_rxn, prot_pool);
            umin_aero = probeUmin(ecModel, GEM, ex_rxn, ...
                currentMu, 'aerobic', bioRxn_GEM, ex_o2);
            summaryTbl.Umin(idxAeroRows) = umin_aero;
            if isfinite(umin_aero)
                ecModel_aerobic = setUmin(ecModel_aerobic, ex_rxn, umin_aero, prot_pool);
            else
                fprintf('[GAUKS] Skipping condition because GEM Umin failed; Xi=0: %s\n', condKey);
                summaryTbl.Error_Percent(idxAeroRows) = NaN;
                summaryTbl.XiStatus(idxAeroRows) = "UminFailed";
            end
            if ismember(condKey, failedSet)
                fprintf('[GAUKS] Growth pre-check failed; Xi=0: %s\n', condKey);
                summaryTbl.Error_Percent(idxAeroRows) = NaN;
                summaryTbl.XiStatus(idxAeroRows) = "PrecheckFailed";
            end
        end

        % --- Anaerobic Branch ---
        if AnaerobicModel
            idxAnaRows = find(strcmp(Oxavail, 'anaerobic') & strcmp(exchange_reactions, ex_rxn));
            if ~isempty(idxAnaRows)
                mu_anaero = max(TargetMu(idxAnaRows));
                condKey = sprintf('%s (anaerobic, Mu=%.4f)', ex_rxn, mu_anaero);
                fprintf('[GAUKS] Probing Umin: %s (Anaerobic)\n', ex_rxn);
                ecModel_anaerobic = resetExtendedBranch(ecModel_anaerobic, ex_rxn, prot_pool);
                umin_ana = probeUmin(initial_anaerobic, GEM, ex_rxn, ...
                    mu_anaero, 'anaerobic', bioRxn_GEM, ex_o2);
                summaryTbl.Umin(idxAnaRows) = umin_ana;
                if isfinite(umin_ana)
                    ecModel_anaerobic = setUmin(ecModel_anaerobic, ex_rxn, umin_ana, prot_pool);
                else
                    fprintf('[GAUKS] Skipping condition because GEM Umin failed; Xi=0: %s\n', condKey);
                    summaryTbl.Error_Percent(idxAnaRows) = NaN;
                    summaryTbl.XiStatus(idxAnaRows) = "UminFailed";
                end
                if ismember(condKey, failedSet)
                    fprintf('[GAUKS] Growth pre-check failed; Xi=0: %s\n', condKey);
                    summaryTbl.Error_Percent(idxAnaRows) = NaN;
                    summaryTbl.XiStatus(idxAnaRows) = "PrecheckFailed";
                end
            end
        end
    end

    %% 3. Bisection Calibration
    fprintf('[GAUKS] Starting Bisection Calibration...\n');

    % Calibrate Aerobic Model and update Summary Table
    [ecModel_aerobic, summaryTbl] = calibrateModelMode(ecModel_aerobic, summaryTbl, 'aerobic', bioRxn, failedSet, growthTolerancePct);

    % Calibrate Anaerobic Model and update Summary Table
    if AnaerobicModel
        [ecModel_anaerobic, summaryTbl] = calibrateModelMode(ecModel_anaerobic, summaryTbl, 'anaerobic', bioRxn, failedSet, growthTolerancePct);
    end

    fprintf('[GAUKS] Calibration Complete.\n');
end

function model = resetExtendedBranch(model, ex_rxn, prot_pool)
    poolRow = find(strcmp(model.mets, prot_pool));
    extIdx = find(strcmp(model.rxns, [ex_rxn, '_extended']));
    assert(isscalar(poolRow) && isscalar(extIdx), ...
        'Missing protein pool or extended branch for %s.', ex_rxn);
    model.lb(extIdx) = -1000;
    model.ub(extIdx) = 0;
    model.S(poolRow, extIdx) = 0;
end

%% --- Helper 1: Maximum growth at zero target Xi ---
function mu = probeMuMaxOpen(model, ex_rxn, mode, bioRxn, ex_o2)
    testModel = model;
    if strcmp(mode, 'anaerobic')
        testModel.lb(strcmp(testModel.rxns, ex_o2)) = 0;
    end
    idxBio = find(strcmp(testModel.rxns, bioRxn));
    extIdx = find(strcmp(testModel.rxns, [ex_rxn '_extended']));
    poolRow = find(strcmp(testModel.mets, 'prot_pool'));
    assert(isscalar(idxBio) && isscalar(extIdx) && isscalar(poolRow), ...
        'Missing biomass or sluice branch for %s.', ex_rxn);
    testModel.lb(strcmp(testModel.rxns, ex_rxn)) = -1000;
    testModel.lb(extIdx) = -1000;
    testModel.ub(extIdx) = 0;
    testModel.S(poolRow, extIdx) = 0;
    testModel.c(:) = 0;
    testModel.c(idxBio) = 1;
    sol = solveLP(testModel);
    mu = NaN;
    if ~isempty(sol.x) && sol.stat == 1, mu = sol.x(idxBio); end
end

function umin = probeUmin(model, GEM, ex_rxn, targetMu, mode, bioRxn_GEM, ex_o2)
    % ---------------------------------------------------------------------
    % GAUKS Module: Absolute Stoichiometric Minimum Probing
    % Calculates U_min strictly using the unconstrained base GEM to anchor 
    % the thermodynamic boundary, bypassing all kinetic parameter biases.
    % ---------------------------------------------------------------------

    % Enforce O2 constraints for anaerobic probing on the base GEM
    if strcmp(mode, 'anaerobic')
        GEM.lb(strcmp(GEM.rxns, ex_o2)) = 0; 
    end
    
    % Use the full experimental growth target for the GEM Umin probe.
    bioRxn_GEM = strcmp(GEM.rxns, bioRxn_GEM);
    GEM.lb(bioRxn_GEM) = targetMu;
    GEM.ub(bioRxn_GEM) = targetMu;
    
    % Minimize substrate absorption (Maximize exchange flux)
    GEM.c(:) = 0;
    idxEx = strcmp(GEM.rxns, ex_rxn);
    GEM.lb(idxEx) = -1000; % Ensure boundary is fully open for probing
    GEM.c(idxEx) = 1;      % Maximize the negative flux (Minimize uptake)
    
    % Standard LP solve using the base GEM
    sol1 = solveLP(GEM);
    
    % Safety check: If the base GEM itself cannot reach TargetMu
    if isempty(sol1.x) || sol1.stat ~= 1
        fprintf('[GAUKS Warning] Base GEM cannot achieve TargetMu = %.4f.\n', targetMu);
        umin = NaN;
        return; 
    end
    
    % Extract the absolute stoichiometric minimum uptake
    umin = abs(sol1.x(idxEx));
    
    % Note: The ecModel ('model') is passed for interface compatibility 
    % but kept pristine. No protein pool relaxation is needed anymore!
end

%% --- Helper 2: Calibration Loop ---
function [model, T] = calibrateModelMode(model, T, mode, bioRxn, failedSet, growthTolerancePct)
    idxMode = find(strcmp(T{:,11}, mode)); % Using column 'Condition' (assume 11th col)
    relevantEx = unique(T{:,1}(idxMode));

    for i = 1:numel(relevantEx)
        ex_rxn = relevantEx{i};
        idxRows = idxMode(strcmp(T{:,1}(idxMode), ex_rxn));
        targetMu = max(T{:,3}(idxRows));

        % Check if this condition is in the failed set
        condKey = sprintf('%s (%s, Mu=%.4f)', ex_rxn, mode, targetMu);
        if ismember(condKey, failedSet)
            model = setXiZero(model, ex_rxn);
            fprintf('[GAUKS] Skipping calibration for infeasible condition: %s\n', condKey);
            continue;
        end
        if ~isfinite(T.Umin(idxRows(1)))
            model = setXiZero(model, ex_rxn);
            T.ProteomicCost(idxRows) = 0;
            T.Error_Percent(idxRows) = NaN;
            T.XiStatus(idxRows) = "UminFailed";
            continue;
        end

        fprintf('[GAUKS] Calibrating %s for %s mode (TargetMu: %.3f)...\n', ex_rxn, mode, targetMu);

        [model, bestXi, finalMu, xiStatus] = bisectionXi(model, ex_rxn, targetMu, bioRxn, growthTolerancePct);

        % Populate Summary Table
        T.ProteomicCost(idxRows) = bestXi;
        T.Error_Percent(idxRows) = abs(finalMu - targetMu) / targetMu * 100;
        T.PredictedMu(idxRows) = finalMu;
        T.XiStatus(idxRows) = xiStatus;
    end
end

function model = setXiZero(model, ex_rxn)
    poolRow = find(strcmp(model.mets, 'prot_pool'));
    extIdx = find(strcmp(model.rxns, [ex_rxn '_extended']));
    assert(isscalar(poolRow) && isscalar(extIdx), ...
        'Missing protein pool or extended branch for %s.', ex_rxn);
    model.S(poolRow, extIdx) = 0;
end

%% --- Helper 4: Bisection Core ---
function [model, xi, predictedMu, status] = bisectionXi(model, ex_rxn, targetMu, bioRxn, growthTolerancePct)
    % Find the smallest xi whose maximum growth lies in the requested band.
    lowerMu = targetMu * (1 - growthTolerancePct / 100);
    upperMu = targetMu * (1 + growthTolerancePct / 100);
    solveTol = 1e-7;
    maxIter = 100; low = 0; high = 15;
    extIdx  = find(strcmp(model.rxns, [ex_rxn '_extended']));
    protRow = find(strcmp(model.mets, 'prot_pool'));
    bioIdx  = find(strcmp(model.rxns, bioRxn));
    exIdx   = find(strcmp(model.rxns, ex_rxn));
    assert(isscalar(extIdx) && isscalar(protRow) && ...
        isscalar(bioIdx) && isscalar(exIdx), ...
        'Missing biomass, exchange, or sluice branch for %s.', ex_rxn);

    % Simulate excess substrate
    originalLB = model.lb(exIdx);
    model.lb(exIdx) = -1000;

    model.S(protRow, extIdx) = low;
    sol = solveLP(model);
    if isempty(sol.x) || sol.stat ~= 1
        xi = 0; predictedMu = NaN; status = "BaselineSolveFailed";
        model.lb(exIdx) = originalLB;
        return;
    end
    baselineMu = sol.x(bioIdx);
    predictedMu = baselineMu;
    xi = 0;
    if baselineMu < lowerMu - solveTol
        status = "BaselineBelowTarget";
        model.lb(exIdx) = originalLB;
        return;
    end
    if baselineMu <= upperMu + solveTol
        status = "AlreadyMatched";
        model.lb(exIdx) = originalLB;
        return;
    end

    bestXi = NaN;
    bestMu = NaN;
    % Search only Xi in [0, 15]. An infeasible upper endpoint is still a
    % valid bracket: smaller Xi values may remain feasible and match growth.
    model.S(protRow, extIdx) = high;
    sol = solveLP(model);
    if ~isempty(sol.x) && sol.stat == 1
        highMu = sol.x(bioIdx);
        if highMu > upperMu + solveTol
            xi = high; predictedMu = highMu;
            status = "UpperBoundNotReached";
            model.lb(exIdx) = originalLB;
            return;
        end
        if highMu >= lowerMu - solveTol
            bestXi = high;
            bestMu = highMu;
        end
    end

    for iter = 1:maxIter
        mid = (low + high) / 2;
        model.S(protRow, extIdx) = mid;
        sol = solveLP(model);

        if ~isempty(sol.x) && sol.stat == 1
            mu = sol.x(bioIdx);
            if mu > upperMu + solveTol
                low = mid;
            else
                high = mid;
                if mu >= lowerMu - solveTol
                    bestXi = mid;
                    bestMu = mu;
                end
            end
        else
            high = mid;
        end
        if high - low <= 1e-8 * max(1, high)
            break;
        end
    end

    if isfinite(bestXi)
        xi = bestXi;
        predictedMu = bestMu;
        status = "Converged";
        fprintf('       Within %.1f%% band: Xi = %.6f, Mu = %.6f, target = %.6f\n', ...
            growthTolerancePct, xi, predictedMu, targetMu);
    else
        xi = 0;
        predictedMu = baselineMu;
        status = "NoFeasibleXiInRange";
    end
    model.S(protRow, extIdx) = xi;

    % Restore Switch
    model.lb(exIdx) = originalLB;
end
