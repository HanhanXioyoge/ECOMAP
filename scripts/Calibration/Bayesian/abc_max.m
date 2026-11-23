function [rmse_final, exp_out, sim_out, diagnostics] = abc_max(ecModel, kcat_random_all, growthdata, UnconstrainedGrowth, C13Fluxdata, proc, ...
    sample_generation, j, bioRxn, c_source, rxn2block, org_name, C13ReactionMap, rmseMode, aggregationMode, synchronizeSluiceUptake)

    if nargin < 14 || isempty(rmseMode)
        rmseMode = 'flux';
    end
    rmseMode = validatestring(rmseMode, {'flux', 'carbon'});
    if nargin < 15 || isempty(aggregationMode)
        aggregationMode = 'conditionWeighted';
    end
    aggregationMode = validatestring(aggregationMode, {'conditionWeighted', 'datasetEqual'});
    sluice = [];
    if nargin >= 16 && synchronizeSluiceUptake
        sluice = findSluiceGates(ecModel);
    end
    nstep = sample_generation / proc;
    rmse_final = zeros(1, nstep);
    auditAllConditions = nargout >= 4 && nstep == 1;
    kcat_sample = kcat_random_all(:, (j-1)*nstep+1 : j*nstep);
    
    exp_out = []; sim_out = []; 
    diagnostics = struct('nSFeasible', NaN, 'nMFeasible', NaN, ...
        'nFValid', 0, 'nFPenalty999', 0, 'sPenalty999', false, ...
        'mPenalty999', false);
    for k = 1:nstep
        current_kcats = kcat_sample(:, k);
        ecModel.enzymeConstraints.kcat = current_kcats;
        model_k = UpdateSmatrix(ecModel); 
        
        % --- Scenario 1: Constrained Experiments ---
        rmse_1 = NaN; exp_1 = []; sim_1 = [];
        if ~isempty(growthdata)
            [rmse_1, exp_1, sim_1, nSFeasible] = rmsecal(model_k, growthdata, true, bioRxn, c_source, rxn2block, org_name, rmseMode, auditAllConditions, sluice);
            if nstep == 1, diagnostics.nSFeasible = nSFeasible; end
        end
        
        % --- Scenario 2: Unconstrained Experiments ---
        rmse_2 = NaN; exp_2 = []; sim_2 = [];
        if ~isempty(UnconstrainedGrowth)
            [rmse_2, exp_2, sim_2, nMFeasible] = rmsecal(model_k, UnconstrainedGrowth, false, bioRxn, c_source, rxn2block, org_name, rmseMode, auditAllConditions, sluice);
            if nstep == 1, diagnostics.nMFeasible = nMFeasible; end
        end

        % --- Scenario 3: 13C Flux Data ---
        rmse_3 = NaN; 
        if ~isempty(C13Fluxdata) && isstruct(C13Fluxdata) && isfield(C13Fluxdata, 'reactions')
            try
                % Calculate RMSE for all conditions and average
                nConditions = length(C13Fluxdata.conditions);
                rmse_conditions = zeros(nConditions, 1);

                for condIdx = 1:nConditions
                    [rmse_c, ~, ~] = rmsecal_13C(model_k, C13Fluxdata, condIdx, bioRxn, c_source, C13ReactionMap, rmseMode);
                    rmse_conditions(condIdx) = rmse_c;
                end

                % Average RMSE across all conditions (ignore NaN)
                rmse_3 = mean(rmse_conditions(~isnan(rmse_conditions)));
                n3 = sum(~isnan(rmse_conditions));  % Count valid conditions
                if nstep == 1
                    diagnostics.nFValid = n3;
                    diagnostics.nFPenalty999 = sum(rmse_conditions == 999);
                end
            catch ME
                warning('13C RMSE calculation failed: %s', ME.message);
                rmse_3 = NaN;
                n3 = 0;
            end
        end

        % --- Weighted Average RMSE ---
        % RMSE_final = sum(n_k * RMSE_k) / sum(n_k)
        % Handles cases where any dataset is missing
        n1 = height(growthdata);   % Number of experiments in constrained data
        n2 = height(UnconstrainedGrowth);  % Number of experiments in unconstrained data
        if ~isempty(C13Fluxdata) && isstruct(C13Fluxdata) && isfield(C13Fluxdata, 'reactions')
            n3 = sum(~isnan(rmse_conditions));  % Count valid conditions
        else
            n3 = 0;
        end

        % Calculate weighted average (only use available datasets)
        rmse_values = [];
        weights = [];

        if ~isnan(rmse_1) && n1 > 0
            rmse_values = [rmse_values, rmse_1];
            weights = [weights, n1];
        end
        if ~isnan(rmse_2) && n2 > 0
            rmse_values = [rmse_values, rmse_2];
            weights = [weights, n2];
        end
        if ~isnan(rmse_3) && n3 > 0
            rmse_values = [rmse_values, rmse_3];
            weights = [weights, n3];
        end
        if nstep == 1
            diagnostics.sPenalty999 = rmse_1 == 999;
            diagnostics.mPenalty999 = rmse_2 == 999;
        end

        if isempty(rmse_values)
            rmse_final(1, k) = NaN;
        elseif strcmp(aggregationMode, 'datasetEqual')
            rmse_final(1, k) = mean(rmse_values);
        else
            rmse_final(1, k) = sum(weights .* rmse_values) / sum(weights);
        end
        
        if nstep == 1 && sample_generation == 1
            exp_out = [exp_1; exp_2];
            sim_out = [sim_1; sim_2];
        end
        clear model_k; % Protect 32GB RAM
    end
end

function [rmse, exp_complete, simulated_out, nFeasible] = rmsecal(ecModel, data, constrain, objective, c_source, rxn2block, org_name, rmseMode, auditAllConditions, sluice)
    % RMSECAL: Calculates Net Carbon Flux RMSE with Circuit Breaker logic.

    num_exps = height(data);
    constraints = data.Properties.VariableNames;
    ex_mets = constraints(4:10); % ace, eth, gly, pyr, co2, o2, nh4
    [~, ex_idx] = ismember(ex_mets, ecModel.rxns);
    prot_idx = find(strcmp(ecModel.rxns, 'prot_pool_exchange'));
    
    % exp_all: [sub, u, ace, eth, gly, pyr, co2, o2, nh4]
    exp_all = table2array(data(:, 2:10)); 
    is_anaero = strcmp(data{:, 11}, 'anaerobic') | strcmp(data{:, 11}, 'limited');
    
    simulated_out = zeros(num_exps, 9);
    rmse_vec = zeros(num_exps, 1);
    
    % --- CRITICAL: Initialize fail flag ---
    any_failed = false; 
    nFeasible = 0;
    if nargin < 9, auditAllConditions = false; end

    for i = 1:num_exps
        model_tmp = ecModel;
        sub_name = data{i, 1};
        sub_uptake = data{i, 2};
        target_mu = data{i, 3};
        
        if is_anaero(i), model_tmp = anaerobicModel(model_tmp, org_name); end
        
        sub_idx = find(strcmp(model_tmp.rxns, sub_name));
        obj_idx = find(strcmp(model_tmp.rxns, objective));
        idx_complete = [sub_idx, obj_idx, ex_idx];
        
        % --- 3. CONSTRAINTS & OBJECTIVES ---
        model_tmp.c(:) = 0; 
        idx_products = ex_idx(1:5); % Ace, Eth, Gly, Pyr, CO2
        idx_nutrients = ex_idx(6:7);  % O2, NH4
        current_data = exp_all(i, 3:9);
        
        % Apply byproduct/nutrient boundaries
        %{
        nan_mask_ex = isnan(exp_all(i, 3:9));
        model_tmp.lb(ex_idx(~nan_mask_ex)) = exp_all(i, find(~nan_mask_ex) + 2);
        model_tmp.lb(idx_products(nan_mask_ex(1:5))) = 0;
        model_tmp.lb(idx_nutrients(nan_mask_ex(6:7))) = -1000;
        %}
        model_tmp.lb(idx_products) = 0;
        if ~isnan(current_data(6))
            model_tmp.lb(idx_nutrients(1)) = current_data(6);
        else
            model_tmp.lb(idx_nutrients(1)) = -1000;
        end
        if ~isnan(current_data(7))
            model_tmp.lb(idx_nutrients(2)) = current_data(7);
        else
            model_tmp.lb(idx_nutrients(2)) = -1000;
        end

        if ~isempty(sluice)
            % The standard exchange controls net uptake. Close alternate
            % gates and their extended branches, leaving basal bounds and
            % the protein cost of each branch intact.
            inactive = sluice.gate ~= sub_idx;
            model_tmp.lb(sluice.gate(inactive)) = 0;
            model_tmp.lb(sluice.extended(inactive)) = 0;
            model_tmp.lb(sluice.extended(~inactive)) = sluice.openLB(~inactive);
        end

        if ~constrain
            %% MODE 1: UNCONSTRAINED (Predict Max Growth)
            model_tmp.lb(strcmp(model_tmp.rxns, c_source)) = 0;
            model_tmp.lb(sub_idx) = -1000; 
            model_tmp.c(obj_idx) = 1; 
            sol = solveLP(model_tmp);
            
            % Secondary step: Protein Minimization (pFBA)
            if ~isempty(sol.x) && sol.stat == 1
                model_tmp.lb(obj_idx) = sol.f * 0.99;
                model_tmp.c(:) = 0; model_tmp.c(prot_idx) = 1;
                sol = solveLP(model_tmp);
            end
        else
            %% MODE 2: CONSTRAINED (Fixed Uptake)
            model_tmp.lb(strcmp(model_tmp.rxns, c_source)) = 0;
            model_tmp.lb(sub_idx) = ternary(isnan(sub_uptake), -1000, sub_uptake);
            model_tmp.c(obj_idx) = 1;
            sol = solveLP(model_tmp);
            
            if ~isempty(sol.x) && sol.stat == 1
                model_tmp.lb(obj_idx) = sol.f * 0.99;
                model_tmp.c(:) = 0; model_tmp.c(prot_idx) = 1;
                sol = solveLP(model_tmp);
            end
        end
        
        % --- 4. CIRCUIT BREAKER & RMSE CALCULATION ---
        if ~isempty(sol.x) && sol.stat == 1
            nFeasible = nFeasible + 1;
            valid_mask = ~isnan(exp_all(i, :));
            % ----------------------------------------------------------
            % Select RMSE calculation mode
            % ----------------------------------------------------------
            if strcmp(rmseMode,'carbon')
                % Carbon-weighted flux
                c_factors = ecModel.excarbon(idx_complete);
                c_factors(c_factors == 0) = 1;
                exp_flux = exp_all(i,valid_mask) .* c_factors(valid_mask);
                sim_flux = sol.x(idx_complete(valid_mask))' .* c_factors(valid_mask);
            else
                % Raw flux
                exp_flux = exp_all(i,valid_mask);
                sim_flux = sol.x(idx_complete(valid_mask))';
            end
            % ----------------------------------------------------------
            % Additional rxn2block carbon leakage term
            % ----------------------------------------------------------
            rxnblockidx = ismember( ...
                model_tmp.rxns, ...
                setdiff(rxn2block, model_tmp.rxns(idx_complete(2))) ...
            );
            if any(rxnblockidx)
                % Carbon-weighted block flux
                if strcmp(rmseMode,'carbon')
                    sim_block = sol.x(rxnblockidx)' .* ...
                        ecModel.excarbon(rxnblockidx);
                else
                    sim_block = sol.x(rxnblockidx)';
                end
                % Experimental carbon leakage target = 0
                rmse_vec(i)=sqrt(mean( ...
                    ([exp_flux,0]-...
                     [sim_flux,sum(sim_block)]).^2));
            else
                % No rxn2block:
                % calculate RMSE only from measured carbon-weighted fluxes
                rmse_vec(i)=sqrt(mean( ...
                    (exp_flux-sim_flux).^2));
            end
            simulated_out(i, :) = sol.x(idx_complete)';
        else
            % INFEASIBLE: Set flag and break the experiment loop immediately
            any_failed = true;
            if ~auditAllConditions, break; end
        end
    end
    
    % --- 5. FINAL AGGREGATION ---
    if any_failed
        rmse = 999; % Penalty for total failure
        simulated_out(:, :) = NaN; 
    else
        rmse = mean(rmse_vec);
    end
    exp_complete = exp_all;
end

function sluice = findSluiceGates(model)
    rxns = string(model.rxns);
    extended = find(endsWith(rxns, '_extended'));
    stem = extractBefore(rxns(extended), strlength(rxns(extended)) - strlength('_extended') + 1);
    [hasGate, gate] = ismember(stem, rxns);
    reversed = ~hasGate & endsWith(stem, '_REV');
    [hasGate(reversed), gate(reversed)] = ismember(erase(stem(reversed), '_REV'), rxns);
    assert(all(hasGate & ismember(stem + "_basal", rxns)), ...
        'Each GAUKS extended branch must have a standard gate and a basal branch.');
    assert(~any(ismember(rxns(extended), model.enzymeConstraints.rxns) | ...
        ismember(stem + "_basal", model.enzymeConstraints.rxns) | ...
        ismember(rxns(gate), model.enzymeConstraints.rxns)), ...
        'GAUKS exchange reactions must be outside the sampled enzyme constraints.');
    sluice = struct('gate', gate, 'extended', extended, 'openLB', model.lb(extended));
    sluice.openLB(sluice.openLB == 0) = -1000;
end

function y = ternary(cond, a, b), if cond, y = a; else, y = b; end, end
