function results = run_all_model_rmse(rmseMode)
%RUN_ALL_MODEL_RMSE Evaluate saved ecGEMs on independent Train/Test data.
% From the repository root:
%   addpath('projects/Overall_Analysis/train_and_test');
%   T = run_all_model_rmse;                 % raw flux RMSE (default)
%   T = run_all_model_rmse('carbon');       % carbon-weighted RMSE
%
% One row per saved model and split. S_Growth_RMSE and
% S_Exchange_RMSE partition the constrained S observations. The fixed
% substrate uptake is excluded from S_Exchange_RMSE. M has no independent
% test set. Only E. coli has an independent 13C test set; C. glutamicum
% has no 13C observations. Missing metrics are NaN.
%
% Models come from the current canonical MAT banks, including uncalibrated
% models and GAUKS variants. GEM is included in the output with a status,
% but its RMSE is not calculated by the ecGEM calibration functions.

if nargin < 1 || isempty(rmseMode), rmseMode = 'flux'; end
rmseMode = validatestring(rmseMode, {'flux','carbon'});
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(fileparts(here)));
if ~isfile(fullfile(root, 'setup.m'))
    error('RMSE:RootNotFound', 'Could not find the ECOMAP repository root.');
end
if exist('calculateCalibrationRMSE', 'file') ~= 2
    addpath(root);
    setup;
end

project = {'eciML1515','ecYeast','eciCW773'};
org = {'Escherichia coli','Saccharomyces cerevisiae', ...
    'Corynebacterium glutamicum'};
bio = {'biomass','r_2111','CG_biomass_cgl_ATCC13032'};
carbonSource = {'EX_glc__D_e','r_1714','EX_glc_e'};
bank = cell(1,3);
modelDir = fullfile(root,'projects',project{1},'models');
p1 = load(fullfile(modelDir,'eciML1515_models_part1.mat'),'models_part1');
p2 = load(fullfile(modelDir,'eciML1515_models_part2.mat'),'models_part2');
bank{1} = p1.models_part1;
names = fieldnames(p2.models_part2);
for k = 1:numel(names)
    assert(~isfield(bank{1},names{k}), 'RMSE:DuplicateModel', ...
        'Duplicate model field: %s', names{k});
    bank{1}.(names{k}) = p2.models_part2.(names{k});
end
y = load(fullfile(root,'projects',project{2},'models', ...
    'ecYeast_models.mat'),'ecYeast_models');
c = load(fullfile(root,'projects',project{3},'models', ...
    'eciCW773_models.mat'),'eciCW773_models');
bank{2} = y.ecYeast_models;
bank{3} = c.eciCW773_models;

rows = struct('Species',{},'ModelName',{},'ModelStage',{},'Split',{}, ...
    'EvalMode',{},'S_Growth_RMSE',{},'S_Exchange_RMSE',{}, ...
    'M_RMSE',{},'C13_RMSE',{},'S_Total_RMSE',{}, ...
    'n_S_rows',{},'n_M_rows',{},'n_13C_valid',{},'Status',{});
for s = 1:3
    dataDir = fullfile(root,'projects',project{s},'calibration','data');
    assert(isfile(fullfile(dataDir,'BayesianGrowthRates.tsv')) && ...
        isfile(fullfile(dataDir,'test_BayesianGrowthRates.tsv')) && ...
        isfile(fullfile(dataDir,'UnconstrainedMaxGrowth.tsv')), ...
        'RMSE:MissingData', 'Missing S or M data in %s', dataDir);
    modelNames = sort(fieldnames(bank{s}));
    for j = 1:numel(modelNames)
        name = modelNames{j};
        model = bank{s}.(name);
        stage = "Calibrated";
        if strcmp(name,'GEM') || strcmp(name,'Init') || ...
                contains(name,'Uncalibrated') || ...
                ~contains(name,'ABC_') && ~endsWith(name,'_GAUKS')
            stage = "BeforeCalibration";
        end
        if endsWith(name,'_GAUKS'), stage = "GAUKS"; end
        for split = ["Train","Test"]
            row = struct('Species',string(project{s}), ...
                'ModelName',string(name),'ModelStage',stage,'Split',split, ...
                'EvalMode',string(rmseMode), ...
                'S_Growth_RMSE',NaN,'S_Exchange_RMSE',NaN, ...
                'M_RMSE',NaN,'C13_RMSE',NaN,'S_Total_RMSE',NaN, ...
                'n_S_rows',NaN,'n_M_rows',NaN,'n_13C_valid',NaN, ...
                'Status',"OK");
            if strcmp(name,'GEM')
                row.Status = "GEM has no enzymeConstraints; ecGEM RMSE evaluator is inapplicable";
            elseif ~isstruct(model) || ~isfield(model,'enzymeConstraints') || ...
                    ~isfield(model.enzymeConstraints,'kcat')
                row.Status = "Missing enzymeConstraints.kcat";
            else
                useM = split == "Train";
                useF = (s ~= 3 && split == "Train") || ...
                    (s == 1 && split == "Test");
                if useF
                    if split == "Train", f = '13CFluxdata.tsv';
                    else, f = 'test_13CFluxdata.tsv'; end
                    assert(isfile(fullfile(dataDir,f)), 'RMSE:Missing13CData', ...
                        'Expected 13C data file: %s', fullfile(dataDir,f));
                end
                try
                    % Some saved GECKO models have no .type; ECMpy and
                    % PRESTO use their own evaluator regardless of .type.
                    modeltype = 'Bayesian';
                    if isfield(model,'type'), modeltype = model.type; end
                    if startsWith(name,'ECMpy'), modeltype = 'ECMpy'; end
                    if startsWith(name,'PRESTO'), modeltype = 'PRESTO'; end
                    if startsWith(name,'GECKO'), modeltype = 'GECKO'; end
                    score = calculateCalibrationRMSE(model,true,useM,useF, ...
                        bio{s},carbonSource{s},dataDir,org{s},modeltype, ...
                        rmseMode,[],char(split));
                    parts = calculateCalibrationRMSEComponents(model, ...
                        bio{s},carbonSource{s},dataDir,org{s},modeltype, ...
                        rmseMode,[],char(split),score);
                    row.S_Growth_RMSE = parts.rmseGrowth;
                    row.S_Exchange_RMSE = parts.rmseExchangeFlux;
                    row.S_Total_RMSE = score.rmseConstraint;
                    row.M_RMSE = score.rmseUnconstrained;
                    row.C13_RMSE = score.rmse13C;
                    row.n_S_rows = score.nSRows;
                    row.n_M_rows = score.nMRows;
                    row.n_13C_valid = score.nFValid;
                catch ME
                    row.Status = string(ME.identifier) + ": " + string(ME.message);
                    warning('RMSE:EvaluationFailed', '%s / %s / %s: %s', ...
                        project{s},name,split,ME.message);
                end
            end
            rows(end+1) = row; %#ok<AGROW>
            fprintf('[RMSE] %s | %s | %s | %s\n', ...
                project{s},name,split,row.Status);
        end
        % Keep partial runs separate from the completed result file.
        results = struct2table(rows);
        writetable(results,fullfile(here, ...
            ['all_model_rmse_' rmseMode '_progress.csv']));
    end
end
% The final CSV is written only after all models and splits were visited.
writetable(results,fullfile(here,['all_model_rmse_' rmseMode '.csv']));
fprintf('[RMSE] Saved %d rows to %s\n',height(results),here);
end
