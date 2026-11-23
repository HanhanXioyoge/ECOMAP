%% =========================================================================
%  ECOMAP Proteome Audit: Paired Before vs. After GAUKS (E. coli & S. cerevisiae)
%  求解口径: PRESTO Supplementary Method 3 (Eq. 8) 最小化总蛋白池消耗
%  评价口径: 直接对比 Before GAUKS vs. After GAUKS（不再区分 GAUKS_Active）
%  评价指标: 全细胞 log10-PCC / Spearman (交集 + PRESTO Set1/Set2) / RMdSE /
%            极端酶数 (>1.5 & >2.0) / 覆盖度 / 8大代谢通路分层相关性 /
%            双侧配对 Wilcoxon 检验 & 95% Bootstrap CI
%  说明: 已跳过 ECMpy，同步兼容 integrated (usage_prot_*) 与 basic/isozyme (GECKO) 模式
%% =========================================================================

%% 1. 加载大肠杆菌与酿酒酵母模型
%{
eciML1515_kcatRepo_Location = fullfile(findECOMAProot, 'projects', 'eciML1515', 'calibration');
modelDir = fullfile(findECOMAProot, 'projects', 'eciML1515', 'models');
load(fullfile(modelDir, 'eciML1515_models_part1.mat'), 'models_part1');
load(fullfile(modelDir, 'eciML1515_models_part2.mat'), 'models_part2');
eciML1515_models = models_part1;
for name = fieldnames(models_part2)'
    eciML1515_models.(name{1}) = models_part2.(name{1});
end

ecYeast_Location = fullfile(findECOMAProot, 'projects', 'ecYeast');
ecYeast_kcatRepo_Location = fullfile(ecYeast_Location, 'calibration');
load(fullfile(ecYeast_Location, 'models', 'ecYeast_models.mat'));
%}

%% 2. 物种与全局参数配置
speciesNames   = ["eciML1515", "ecYeast"];
keggOrgCodes   = ["eco", "sce"];
modelSets      = {eciML1515_models, ecYeast_models};
modelLocations = {eciML1515_kcatRepo_Location, ecYeast_kcatRepo_Location};
ecGEM_bioRxns  = {'biomass', 'r_2111'};

uptakeCap      = 1000;     % 底物与蛋白池放开上界
nonInfMargin   = -0.002;   % 非劣效边界 (ΔPCC >= -0.002)
nBoot          = 2000;     % Bootstrap 重抽样次数
rng(42);

% 8 大代谢通路标准顺序（与图 1c 对齐）
pathwayList = [ ...
    "Glycolysis / Gluconeogenesis"; ...
    "TCA Cycle & Glyoxylate"; ...
    "Pentose Phosphate Pathway"; ...
    "Oxidative Phosphorylation"; ...
    "Amino Acid Biosynthesis"; ...
    "Nucleotide & Purine/Pyrimidine"; ...
    "Lipid & Cofactor Metabolism"; ...
    "Substrate Transport & Boundary" ...
];
nPW = numel(pathwayList);

% PRESTO 原文口径：酵母剔除 3 个温度胁迫条件，大肠保留全部 31 个条件
excludeConds = containers.Map( ...
    {'eciML1515', 'ecYeast'}, ...
    {{}, {'Lahtvee2017_Temp33', 'Lahtvee2017_Temp36', 'Lahtvee2017_Temp38'}} ...
);

outputDir = fileparts(mfilename('fullpath'));
if isempty(outputDir), outputDir = pwd; end
outFile = fullfile(outputDir, 'GAUKS_Proteome_Audit.xlsx');

R_cond = {};                 % 全细胞逐条件配对结果
R_pw   = cell(25000, 16);    % 8大通路逐条件配对结果（预分配提速）
pwRow  = 0;

%% 3. 主循环：大肠杆菌 (s=1) 与 酿酒酵母 (s=2)
for s = 1:2
    sp      = char(speciesNames(s));
    orgCode = char(keggOrgCodes(s));
    M       = modelSets{s};
    dataDir = fullfile(modelLocations{s}, 'data');
    fprintf('\n==================== Processing %s ====================\n', sp);

    % 3.0 加载或自动从 KEGG 拉取 8 大通路映射表
    pwCacheFile = fullfile(outputDir, sprintf('%s_8pathways.tsv', sp));
    basePwSets  = loadOrFetchPathwaySets(pwCacheFile, orgCode, pathwayList);

    % 3.1 读取 abs_proteomics.tsv
    optsP = detectImportOptions(fullfile(dataDir, 'abs_proteomics.tsv'), ...
        'FileType', 'text', 'Delimiter', '\t');
    optsP.VariableNamingRule = 'preserve';
    protTbl = readtable(fullfile(dataDir, 'abs_proteomics.tsv'), optsP);
    expProtIDs = strtrim(string(protTbl{:, 1}));
    protConds  = string(protTbl.Properties.VariableNames(2:end));

    % 3.2 读取 growth_rates.tsv (自动兼容无表头/有表头及历史别名)
    grTbl = readGrowthRatesRobust(fullfile(dataDir, 'growth_rates.tsv'));
    protAliases = regexprep(protConds, '[^A-Za-z0-9_]', '_');
    assert(numel(unique(protAliases)) == numel(protAliases), ...
        'ProteomeAudit:AmbiguousConditions', ...
        '%s 的蛋白组条件名在规范化后发生冲突。', sp);
    [matchedExact, ~] = ismember(grTbl.condition, protConds);
    [matchedAlias, protIdx] = ismember(grTbl.condition, protAliases);
    matchedAlias = matchedAlias & ~matchedExact;
    grTbl.condition(matchedAlias) = protConds(protIdx(matchedAlias));

    % 3.3 读取 csource.tsv
    optsC = detectImportOptions(fullfile(dataDir, 'csource.tsv'), ...
        'FileType', 'text', 'Delimiter', '\t');
    optsC.VariableNamingRule = 'preserve';
    csTbl = readtable(fullfile(dataDir, 'csource.tsv'), optsC);
    csRxns  = strtrim(string(csTbl{:, 1}));
    csConds = string(csTbl.Properties.VariableNames(2:end));

    % 取三个文件共有的有效条件，并按 PRESTO 口径过滤温度胁迫
    commonConds = intersect(intersect(protConds, grTbl.condition, 'stable'), csConds, 'stable');
    excl = string(excludeConds(sp));
    commonConds = commonConds(~ismember(commonConds, excl));
    fprintf('有效验证条件数: %d\n', numel(commonConds));
    assert(~isempty(commonConds), 'ProteomeAudit:NoCommonConditions', ...
        '%s 的蛋白组、生长率和碳源文件没有共同的有效条件。', sp);

    % 预先找出 PRESTO Set (i)：在所有有效条件下均被定量测出 (>0 且非 NaN) 的共有蛋白
    expMatAll = double(protTbl{:, cellstr(commonConds)});
    isQuantAllConds = all(~isnan(expMatAll) & expMatAll > 0, 2);
    prestoSet1_IDs = expProtIDs(isQuantAllConds);

    % 3.4 扫描所有成对模型 (Base vs Base_GAUKS)，跳过 ECMpy
    modelFields = fieldnames(M);
    gauksFields = modelFields(endsWith(modelFields, '_GAUKS'));

    for p = 1:numel(gauksFields)
        gauksName = gauksFields{p};
        baseName  = erase(gauksName, '_GAUKS');
        if ~isfield(M, baseName), continue; end

        methodGroup = classifyMethod(baseName);
        if methodGroup == "ECMpy"
            fprintf('  [%d/%d] 跳过 ECMpy: %s\n', p, numel(gauksFields), baseName);
            continue;
        end

        mB = M.(baseName);
        mG = M.(gauksName);

        ibB = findRxnIDs(mB, ecGEM_bioRxns{s});
        ibG = findRxnIDs(mG, ecGEM_bioRxns{s});
        poolRxnB = findPoolRxn(mB);
        poolRxnG = findPoolRxn(mG);

        if ibB == 0 || ibG == 0 || poolRxnB == 0 || poolRxnG == 0
            fprintf('[跳过] %s: 缺少生物量或蛋白池反应\n', baseName);
            continue;
        end

        % 结合当前模型的胞外跨膜转运反应，补全第 8 类 "Substrate Transport & Boundary"
        modelPwSets = basePwSets;
        transEnz = findBoundaryTransportEnzymes(mB);
        if ~isempty(transEnz)
            modelPwSets{nPW} = unique([modelPwSets{nPW}; transEnz]);
        end

        fprintf('  [%d/%d] 正在验证: %s (%s)\n', p, numel(gauksFields), baseName, methodGroup);

        for cIdx = 1:numel(commonConds)
            cond   = char(commonConds(cIdx));
            muExp  = grTbl.mu_exp(grTbl.condition == string(cond));
            csVals = double(csTbl.(cond));
            expVec = double(protTbl.(cond));

            % --- 求解 Before GAUKS (mB) ---
            [okB, predIDsB, predValB] = solveMinProtPool( ...
                mB, ibB, poolRxnB, muExp, csRxns, csVals, uptakeCap, false);

            % --- 求解 After GAUKS (mG) ---
            [okG, predIDsG, predValG] = solveMinProtPool( ...
                mG, ibG, poolRxnG, muExp, csRxns, csVals, uptakeCap, true);

            if ~okB || ~okG
                R_cond(end+1, :) = {string(sp), string(methodGroup), string(baseName), string(cond), ...
                    muExp, double(okB), double(okG), ...
                    NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN}; %#ok<AGROW>
                continue;
            end

            % --- 计算全细胞 Before 与 After 全套指标 ---
            metB = computeProteomeMetrics(predIDsB, predValB, expProtIDs, expVec, prestoSet1_IDs);
            metG = computeProteomeMetrics(predIDsG, predValG, expProtIDs, expVec, prestoSet1_IDs);

            delta_r     = metG.r - metB.r;
            delta_rho   = metG.rho_inter - metB.rho_inter;
            neg_d_rmdse = metB.rmdse - metG.rmdse; % >0 表示误差减小

            R_cond(end+1, :) = { ...
                string(sp), string(methodGroup), string(baseName), string(cond), muExp, ...
                1, 1, ...
                metB.n_cov, metG.n_cov, ...
                metB.r, metG.r, delta_r, ...
                metB.rho_inter, metG.rho_inter, delta_rho, ...
                metB.rho_set1, metG.rho_set1, ...
                metB.rho_set2, metG.rho_set2, ...
                metB.rmdse, metG.rmdse, neg_d_rmdse, ...
                metB.ext15, metG.ext15, metB.ext20, metG.ext20 ...
            }; %#ok<AGROW>

            % --- 计算 8 大代谢通路分层指标 ---
            if metB.n_cov >= 3 && metG.n_cov >= 3
                for w = 1:nPW
                    pwEnz = modelPwSets{w};
                    if isempty(pwEnz), continue; end
                    pwB = computeSubsetMetrics(predIDsB, predValB, expProtIDs, expVec, pwEnz);
                    pwG = computeSubsetMetrics(predIDsG, predValG, expProtIDs, expVec, pwEnz);

                    pwRow = pwRow + 1;
                    if pwRow > size(R_pw, 1)
                        R_pw(end+10000, 1) = {[]}; % 动态扩容
                    end
                    R_pw(pwRow, :) = { ...
                        string(sp), string(methodGroup), string(baseName), string(cond), pathwayList(w), ...
                        pwB.n_cov, pwG.n_cov, ...
                        pwB.r, pwG.r, pwG.r - pwB.r, ...
                        pwB.rho, pwG.rho, pwG.rho - pwB.rho, ...
                        pwB.rmdse, pwG.rmdse, pwB.rmdse - pwG.rmdse ...
                    };
                end
            end
        end
    end
end

%% 4. 整理逐条件配对表 & 全细胞/通路汇总表
condCols = { ...
    'Species', 'MethodGroup', 'ModelBase', 'Condition', 'MuExp', ...
    'Feasible_Before', 'Feasible_After', ...
    'Cov_Before', 'Cov_After', ...
    'PCC_Before', 'PCC_After', 'Delta_PCC', ...
    'Spearman_Before', 'Spearman_After', 'Delta_Spearman', ...
    'PRESTO_Set1_Rho_Before', 'PRESTO_Set1_Rho_After', ...
    'PRESTO_Set2_Rho_Before', 'PRESTO_Set2_Rho_After', ...
    'RMdSE_Before', 'RMdSE_After', 'NegDelta_RMdSE', ...
    'Ext15_Before', 'Ext15_After', 'Ext20_Before', 'Ext20_After'};

assert(~isempty(R_cond), 'ProteomeAudit:NoModelPairs', ...
    '没有可导出的模型/条件配对结果。');
T_cond  = cell2table(R_cond, 'VariableNames', condCols);
T_valid = T_cond(T_cond.Feasible_Before == 1 & T_cond.Feasible_After == 1, :);

% 全细胞汇总：按 MethodGroup 与 ModelBase（直接对比 Before vs After GAUKS）
T_sumMethod = buildSummaryTable(T_valid, {'Species', 'MethodGroup'}, nonInfMargin, nBoot);
T_sumModel  = buildSummaryTable(T_valid, {'Species', 'ModelBase'}, nonInfMargin, nBoot);

% 8 大通路分层汇总
pwCols = { ...
    'Species', 'MethodGroup', 'ModelBase', 'Condition', 'Pathway', ...
    'Cov_Before', 'Cov_After', ...
    'PCC_Before', 'PCC_After', 'Delta_PCC', ...
    'Spearman_Before', 'Spearman_After', 'Delta_Spearman', ...
    'RMdSE_Before', 'RMdSE_After', 'NegDelta_RMdSE'};

if pwRow > 0
    T_pw = cell2table(R_pw(1:pwRow, :), 'VariableNames', pwCols);
    T_sumPW       = buildPathwaySummaryTable(T_pw, {'Species', 'Pathway'}, pathwayList, nonInfMargin, nBoot);
    T_sumMethodPW = buildPathwaySummaryTable(T_pw, {'Species', 'MethodGroup', 'Pathway'}, pathwayList, nonInfMargin, nBoot);
else
    T_pw = table(); T_sumPW = table(); T_sumMethodPW = table();
end
if isfile(outFile), delete(outFile); end
%% 5. 导出至 Excel 工作簿
writetable(T_cond, outFile, 'Sheet', 'PerCondition_Paired');
if ~isempty(T_sumMethod),   writetable(T_sumMethod,   outFile, 'Sheet', 'Summary_ByMethod'); end
if ~isempty(T_sumModel),    writetable(T_sumModel,    outFile, 'Sheet', 'Summary_ByModel'); end
if ~isempty(T_sumPW),       writetable(T_sumPW,       outFile, 'Sheet', 'Summary_ByPathway'); end
if ~isempty(T_sumMethodPW), writetable(T_sumMethodPW, outFile, 'Sheet', 'Summary_ByMethodPathway'); end
if ~isempty(T_pw),          writetable(T_pw,          outFile, 'Sheet', 'PerCondition_Pathway'); end

fprintf('\n全部计算完成！结果已保存至:\n  %s\n', outFile);
if ~isempty(T_sumMethod)
    fprintf('\n--- 全细胞汇总 (Before vs After GAUKS) ---\n');
    disp(T_sumMethod(:, {'Species', 'MethodGroup', 'N_Pairs', ...
        'Med_PCC_Before', 'Med_PCC_After', 'Wilcoxon_p_PCC', 'NonInferior_Pct'}));
end
if ~isempty(T_sumPW)
    fprintf('\n--- 8 大代谢通路分层汇总 (Before vs After GAUKS) ---\n');
    disp(T_sumPW(:, {'Species', 'Pathway', 'N_Pairs', 'Med_Cov_After', ...
        'Med_PCC_Before', 'Med_PCC_After', 'Delta_PCC_95CI', 'Wilcoxon_p_PCC'}));
end


%% =========================================================================
%  局部辅助函数
%% =========================================================================

function pwSets = loadOrFetchPathwaySets(cacheFile, orgCode, pathwayList)
% 优先读取本地 <Species>_8pathways.tsv；若不存在则自动从 KEGG REST API 拉取并缓存
nPW = numel(pathwayList);
pwSets = repmat({strings(0,1)}, nPW, 1);

if ~isfile(cacheFile)
    fprintf('  未检测到本地通路映射表，正在从 KEGG (%s) 自动拉取...\n', orgCode);
    try
        tbl = fetchKegg8Pathways(orgCode, pathwayList);
        writetable(tbl, cacheFile, 'FileType', 'text', 'Delimiter', '\t');
        fprintf('  已缓存至: %s (%d 条映射)\n', cacheFile, height(tbl));
    catch ME
        warning('ProteomeAudit:KEGGFetchFailed', ...
            'KEGG 在线拉取失败 (%s)。请先离线生成 %s 后重跑。', ME.message, cacheFile);
        return;
    end
else
    opts = detectImportOptions(cacheFile, 'FileType', 'text', 'Delimiter', '\t');
    opts.VariableNamingRule = 'preserve';
    tbl = readtable(cacheFile, opts);
end

if isempty(tbl) || height(tbl) == 0, return; end
uCol = strtrim(string(tbl.UniProt));
pCol = strtrim(string(tbl.Pathway));
for w = 1:nPW
    pwSets{w} = unique(uCol(pCol == pathwayList(w)));
end
end

function tbl = fetchKegg8Pathways(orgCode, pathwayList)
% 通过 KEGG REST API 构建 UniProt -> 8 大代谢通路映射表
rules = { ...
    ["00010"]; ...
    ["00020", "00630"]; ...
    ["00030"]; ...
    ["00190"]; ...
    ["00220", "00250", "00260", "00270", "00280", "00290", "00300", ...
     "00310", "00330", "00340", "00350", "00360", "00380", "00400", "01230"]; ...
    ["00230", "00240", "01232"]; ...
    ["00061", "00062", "00071", "00100", "00120", "00130", "00140", ...
     "00561", "00562", "00564", "00565", "00590", "00591", "00592", "00600", ...
     "00730", "00740", "00750", "00760", "00770", "00780", "00785", "00790", "00860"]; ...
    ["02010", "02060"] ...
};

wopt = weboptions('Timeout', 60, 'ContentType', 'text');

% 1. 拉取 UniProt <-> KEGG Gene 映射
txtConv = webread(sprintf('https://rest.kegg.jp/conv/%s/uniprot', orgCode), wopt);
linesConv = splitlines(strtrim(string(txtConv)));
kg2up = containers.Map('KeyType', 'char', 'ValueType', 'any');
for i = 1:numel(linesConv)
    parts = split(linesConv(i), sprintf('\t'));
    if numel(parts) < 2, continue; end
    if startsWith(parts(1), "up:")
        upID = char(erase(parts(1), "up:"));
        kgID = char(parts(2));
    else
        kgID = char(parts(1));
        upID = char(erase(parts(2), "up:"));
    end
    if isKey(kg2up, kgID)
        kg2up(kgID) = [kg2up(kgID); string(upID)];
    else
        kg2up(kgID) = string(upID);
    end
end

% 2. 拉取 KEGG Gene <-> KEGG Pathway 映射
txtLink = webread(sprintf('https://rest.kegg.jp/link/pathway/%s', orgCode), wopt);
linesLink = splitlines(strtrim(string(txtLink)));
prefix = "path:" + string(orgCode);

upList = strings(0, 1);
pwList = strings(0, 1);
for i = 1:numel(linesLink)
    parts = split(linesLink(i), sprintf('\t'));
    if numel(parts) < 2, continue; end
    if startsWith(parts(2), "path:")
        kgID = char(parts(1));
        pwNum = erase(parts(2), prefix);
    else
        pwNum = erase(parts(1), prefix);
        kgID = char(parts(2));
    end
    if ~isKey(kg2up, kgID), continue; end
    ups = kg2up(kgID);
    for w = 1:numel(pathwayList)
        if any(pwNum == rules{w})
            nU = numel(ups);
            upList(end+1:end+nU, 1) = ups;
            pwList(end+1:end+nU, 1) = repmat(pathwayList(w), nU, 1);
        end
    end
end

tbl = unique(table(upList, pwList, 'VariableNames', {'UniProt', 'Pathway'}));
end

function transEnz = findBoundaryTransportEnzymes(model)
% 识别模型中催化胞外代谢物跨膜转运反应的酶，补全 "Substrate Transport & Boundary"
transEnz = strings(0, 1);
mets = string(model.mets(:));
rxns = string(model.rxns(:));

% 识别胞外代谢物（排除 prot_* 伪代谢物）
isExtMet = (endsWith(mets, "_e") | endsWith(mets, "[e]")) & ~startsWith(mets, "prot_");
if isfield(model, 'comps') && isfield(model, 'metComps')
    eCompIdx = find(strcmpi(string(model.comps), "e"), 1);
    if ~isempty(eCompIdx)
        isExtMet = isExtMet | (model.metComps(:) == eCompIdx & ~startsWith(mets, "prot_"));
    end
end
if ~any(isExtMet), return; end

% 找出涉及胞外代谢物的非交换、非 GAUKS 拆分反应
nonZeroPerRxn = sum(model.S ~= 0, 1)';
touchesExt = any(model.S(isExtMet, :) ~= 0, 1)';
isTransRxn = touchesExt & (nonZeroPerRxn >= 2) & ...
             ~endsWith(rxns, "_basal") & ~endsWith(rxns, "_extended");
if ~any(isTransRxn), return; end

% 分支 A: integrated 模式（通过 prot_<UniProt> 伪代谢物直接关联）
isProtMet = startsWith(mets, "prot_") & (mets ~= "prot_pool");
if any(isProtMet)
    hitProt = any(model.S(isProtMet, isTransRxn) ~= 0, 2);
    protNames = mets(isProtMet);
    transEnz = unique(erase(protNames(hitProt), "prot_"));
elseif isfield(model, 'enzymeConstraints') && isfield(model.enzymeConstraints, 'rxnEnzMat') ...
        && isfield(model.enzymeConstraints, 'rxns') && isfield(model.enzymeConstraints, 'enzymes')
    % 分支 B: basic / isozyme 模式
    transRxnNames = rxns(isTransRxn);
    ecRxns = string(model.enzymeConstraints.rxns(:));
    hitR = ismember(ecRxns, transRxnNames);
    if any(hitR)
        hitE = any(model.enzymeConstraints.rxnEnzMat(hitR, :) ~= 0, 1);
        transEnz = unique(string(model.enzymeConstraints.enzymes(hitE)));
    end
end
end

function grTbl = readGrowthRatesRobust(grPath)
% 自动兼容无表头与有表头的 growth_rates.tsv
fid = fopen(grPath, 'r');
assert(fid >= 0, 'ProteomeAudit:MissingGrowthRates', ...
    '无法打开生长率文件: %s', grPath);
firstLine = fgetl(fid);
fclose(fid);
assert(ischar(firstLine), 'ProteomeAudit:EmptyGrowthRates', ...
    '生长率文件为空: %s', grPath);
parts = strsplit(strtrim(firstLine), sprintf('\t'));
assert(numel(parts) >= 2, 'ProteomeAudit:InvalidGrowthRates', ...
    'growth_rates.tsv 至少需要两列: %s', grPath);
hasHeader = isnan(str2double(parts{2}));

if hasHeader
    opts = detectImportOptions(grPath, 'FileType', 'text', 'Delimiter', '\t');
    opts.VariableNamingRule = 'preserve';
    raw = readtable(grPath, opts);
else
    opts = delimitedTextImportOptions('NumVariables', 2, 'Delimiter', '\t');
    opts.VariableTypes = {'string', 'double'};
    raw = readtable(grPath, opts);
end
grTbl = table(strtrim(string(raw{:, 1})), double(raw{:, 2}), ...
    'VariableNames', {'condition', 'mu_exp'});
end

function grp = classifyMethod(baseName)
% 自动区分 GECKO / ECMpy / PRESTO / ABC / SA 等方法来源
s = upper(string(baseName));
if contains(s, "PRESTO")
    grp = "PRESTO";
elseif contains(s, "ECMPY")
    grp = "ECMpy";
elseif contains(s, "GECKO")
    grp = "GECKO";
elseif contains(s, "ABC")
    grp = "ECOMAP_ABC";
elseif contains(s, "MSA") || contains(s, "SSA")
    grp = "ECOMAP_SA";
else
    grp = "Other";
end
end

function idx = findPoolRxn(model)
rxns = string(model.rxns);
idx = find(rxns == "prot_pool_exchange", 1);
if isempty(idx)
    idx = find(contains(rxns, "prot_pool"), 1);
end
if isempty(idx), idx = 0; end
end

function [isOK, protIDs, protAbund] = solveMinProtPool( ...
    model, bioIdx, poolRxnIdx, muExp, csRxns, csVals, uptakeCap, isGauksModel)
% 适配 ECOMAP integrated 模式 (usage_prot_*) 与 basic/isozyme 模式 (如 eciML1515 GECKO):
%   - prot_pool_exchange    : 负向通量 (lb=-Pbudget, ub=0)
%   - GAUKS 总闸门 + 分支   : 允许吸收时同步打开 idStd 与 _extended (保持 _basal U_min 与 _extended ub=0)

isOK = false; protIDs = strings(0,1); protAbund = [];
m = model;
rxnNames = string(m.rxns);

% 1. 放开所有单个酶消耗反应下界 (usage_prot_* 为负向通量，保持 ub=0)
isUsage = startsWith(rxnNames, "usage_prot_") & ~contains(rxnNames, "prot_pool");
if any(isUsage)
    m.lb(isUsage) = min(m.lb(isUsage), -uptakeCap);
    m.ub(isUsage) = 0;
end

% 2. 放开总蛋白池约束 (负向吸收放开 lb，保持 ub=0)
isNegPool = (m.lb(poolRxnIdx) < 0) && (m.ub(poolRxnIdx) <= 0);
origPoolLB = abs(m.lb(poolRxnIdx)); % 用于自动判断单位是 mg/gDW 还是 g/gDW
if isNegPool
    m.lb(poolRxnIdx) = min(m.lb(poolRxnIdx), -max(uptakeCap, 1e5));
    m.ub(poolRxnIdx) = 0;
else
    m.ub(poolRxnIdx) = max(m.ub(poolRxnIdx), max(uptakeCap, 1e5));
end

% 3. 根据 csource.tsv 设置单/多底物边界（同步开关总闸门 idStd，严格保护 GAUKS _basal 与 _extended）
for k = 1:numel(csRxns)
    rBase = csRxns(k);
    val   = csVals(k);
    allowUptake = (val < 0); % csource 表中负值表示该条件培养基提供该底物

    idStd = find(rxnNames == rBase, 1);
    idRev = find(rxnNames == rBase + "_REV", 1);
    idBas = find(rxnNames == rBase + "_basal" | rxnNames == rBase + "_REV_basal", 1);
    idExt = find(rxnNames == rBase + "_extended" | rxnNames == rBase + "_REV_extended", 1);

    if isGauksModel && (~isempty(idBas) || ~isempty(idExt))
        % GAUKS 模型：必须同步开关总闸门 idStd，同时保护 _basal 的 U_min 与 _extended 单向性
        if allowUptake
            if ~isempty(idStd), m.lb(idStd) = -uptakeCap; end % 打开总闸门供应 *_v
            if ~isempty(idExt)
                m.lb(idExt) = -uptakeCap;
                m.ub(idExt) = 0;
            end
        else
            if ~isempty(idStd), m.lb(idStd) = 0; end          % 关闭总闸门
            if ~isempty(idBas), m.lb(idBas) = 0; end
            if ~isempty(idExt)
                m.lb(idExt) = 0;
                m.ub(idExt) = 0;
            end
        end
    elseif ~isempty(idRev)
        m.ub(idRev) = double(allowUptake) * uptakeCap;
    elseif ~isempty(idStd)
        if allowUptake
            m.lb(idStd) = -uptakeCap;
        else
            m.lb(idStd) = 0;
        end
    end
end

% 4. 固定实验生长率 v_bio = mu_exp
m.lb(bioIdx) = muExp;
m.ub(bioIdx) = muExp;

% 5. 目标函数：最小化总蛋白池消耗 (RAVEN solveLP 始终最大化 c'*v)
m.c(:) = 0;
if isNegPool
    m.c(poolRxnIdx) = 1;  % 最大化负通量 = 绝对值最小化（最省蛋白）
else
    m.c(poolRxnIdx) = -1; % 最大化负值 = 正通量最小化
end
sol = solveLP(m, 0);

if isempty(sol) || sol.stat ~= 1 || isempty(sol.x)
    return;
end
isOK = true;

% 6. 提取预测蛋白丰度并统一换算到 mmol/gDW
isMgUnit = (origPoolLB > 5); % >5 说明蛋白池单位是 mg/gDW，否则为 g/gDW

if any(isUsage)
    % --- 分支 A: integrated 模式 (显式 usage_prot_<UniProtID>) ---
    selIdx   = find(isUsage);
    rawFlux  = abs(sol.x(selIdx));
    selNames = rxnNames(selIdx);
    protIDs  = erase(selNames, "usage_prot_");

    if isfield(m, 'enzymeConstraints') && isfield(m.enzymeConstraints, 'enzymes') && isfield(m.enzymeConstraints, 'mw')
        ecEnz = string(m.enzymeConstraints.enzymes(:));
        ecMW  = double(m.enzymeConstraints.mw(:));
        [tf, loc] = ismember(protIDs, ecEnz);
        mwVec = nan(numel(protIDs), 1);
        mwVec(tf) = ecMW(loc(tf));
        medMW = median(mwVec, 'omitnan');
        scale = getUnitScale(isMgUnit, medMW);
        validMW = ~isnan(mwVec) & mwVec > 0;
        rawFlux(validMW) = (rawFlux(validMW) * scale) ./ mwVec(validMW);
    end
    protAbund = rawFlux;

elseif isfield(m, 'enzymeConstraints') && isfield(m.enzymeConstraints, 'rxnEnzMat') ...
        && isfield(m.enzymeConstraints, 'enzymes') && isfield(m.enzymeConstraints, 'mw')
    % --- 分支 B: basic / isozyme 模式 (如 eciML1515 GECKO)，由反应蛋白消耗反算 ---
    poolMetIdx = find(strcmp(m.mets, 'prot_pool'), 1);
    if isempty(poolMetIdx), return; end

    ecRxns = string(m.enzymeConstraints.rxns(:));
    [tfR, locR] = ismember(ecRxns, rxnNames);
    rxnPoolCost = zeros(numel(ecRxns), 1);
    rxnPoolCost(tfR) = abs(full(m.S(poolMetIdx, locR(tfR)))' .* sol.x(locR(tfR)));

    enzMat = double(m.enzymeConstraints.rxnEnzMat);
    ecMW   = double(m.enzymeConstraints.mw(:));
    medMW  = median(ecMW, 'omitnan');
    ecMW(~isfinite(ecMW) | ecMW <= 0) = medMW;

    complexMW = enzMat * ecMW;
    scale = getUnitScale(isMgUnit, medMW);
    rxnMol = zeros(size(rxnPoolCost));
    posC = complexMW > 0;
    rxnMol(posC) = (rxnPoolCost(posC) * scale) ./ complexMW(posC);

    enzMol = full(enzMat' * rxnMol);
    rawIDs = string(m.enzymeConstraints.enzymes(:));
    [protIDs, ~, icU] = unique(rawIDs, 'stable');
    protAbund = accumarray(icU, enzMol);
else
    return;
end
end

function scale = getUnitScale(isMgUnit, medMW)
% 将 (mg/gDW 或 g/gDW) / (Da 或 kDa) 统一换算到 mmol/gDW 所需的系数
if isMgUnit
    if medMW > 500
        scale = 1;     % mg/gDW / Da = mmol/gDW
    else
        scale = 1e-3;  % (mg/gDW * 1e-3) / kDa = mmol/gDW
    end
else
    if medMW > 500
        scale = 1e3;   % (g/gDW * 1e3) / Da = mmol/gDW
    else
        scale = 1;     % g/gDW / kDa = mmol/gDW
    end
end
end

function met = computeProteomeMetrics(predIDs, predVals, expIDs, expVals, prestoSet1_IDs)
% 全细胞指标：EnzymeTuning/PARROT 交集口径 + PRESTO Set(i)/Set(ii) 口径
met = struct('n_cov', 0, 'r', NaN, 'rho_inter', NaN, 'rho_set1', NaN, ...
             'rho_set2', NaN, 'rmdse', NaN, 'ext15', NaN, 'ext20', NaN);

% 1. 常规非零交集口径 (E_pred > 0 且 E_exp > 0)
[~, iP, iE] = intersect(predIDs, expIDs, 'stable');
pSub = predVals(iP);
eSub = expVals(iE);
valid = ~isnan(pSub) & ~isnan(eSub) & (pSub > 0) & (eSub > 0);

met.n_cov = sum(valid);
if met.n_cov >= 3
    logP = log10(pSub(valid));
    logE = log10(eSub(valid));
    diffLog = logP - logE;
    met.r         = corr(logP, logE, 'Type', 'Pearson');
    met.rho_inter = corr(pSub(valid), eSub(valid), 'Type', 'Spearman');
    met.rmdse     = sqrt(median(diffLog.^2));
    met.ext15     = sum(abs(diffLog) > 1.5);
    met.ext20     = sum(abs(diffLog) > 2.0);
end

% 2. PRESTO Set (i): 所有条件均被测出的共有酶
[~, iP1, iE1] = intersect(predIDs, prestoSet1_IDs, 'stable');
if numel(iP1) >= 3
    [~, locE1] = ismember(prestoSet1_IDs(iE1), expIDs);
    p1 = predVals(iP1);
    e1 = expVals(locE1);
    v1 = ~isnan(p1) & ~isnan(e1);
    if sum(v1) >= 3
        met.rho_set1 = corr(p1(v1), e1(v1), 'Type', 'Spearman');
    end
end

% 3. PRESTO Set (ii): 模型注释的全部酶，未测出的实测值补 0
e2 = zeros(numel(predIDs), 1);
[tf, loc] = ismember(predIDs, expIDs);
matchedExp = expVals(loc(tf));
matchedExp(isnan(matchedExp)) = 0;
e2(tf) = matchedExp;
if numel(predVals) >= 3 && std(predVals) > 0 && std(e2) > 0
    met.rho_set2 = corr(predVals, e2, 'Type', 'Spearman');
end
end

function subMet = computeSubsetMetrics(predIDs, predVals, expIDs, expVals, subsetEnzIDs)
% 计算指定代谢通路子集的 log10-PCC、Spearman 与 log10-RMdSE
subMet = struct('n_cov', 0, 'r', NaN, 'rho', NaN, 'rmdse', NaN);

inSub = ismember(predIDs, subsetEnzIDs);
if ~any(inSub), return; end

pIDs  = predIDs(inSub);
pVals = predVals(inSub);
[~, iP, iE] = intersect(pIDs, expIDs, 'stable');
pSub = pVals(iP);
eSub = expVals(iE);
valid = ~isnan(pSub) & ~isnan(eSub) & (pSub > 0) & (eSub > 0);

subMet.n_cov = sum(valid);
if subMet.n_cov >= 3
    logP = log10(pSub(valid));
    logE = log10(eSub(valid));
    if std(logP) > 0 && std(logE) > 0
        subMet.r   = corr(logP, logE, 'Type', 'Pearson');
        subMet.rho = corr(pSub(valid), eSub(valid), 'Type', 'Spearman');
    end
    subMet.rmdse = sqrt(median((logP - logE).^2));
end
end

function T_sum = buildSummaryTable(T_valid, groupVars, nonInfMargin, nBoot)
% 按指定分组字段汇总 Before vs. After GAUKS 全量配对统计（不再区分 Active）
if isempty(T_valid)
    T_sum = table(); return;
end
[G, g1, g2] = findgroups(T_valid.(groupVars{1}), T_valid.(groupVars{2}));
rows = {};

for g = 1:max(G)
    sub = T_valid(G == g, :);
    if isempty(sub), continue; end

    pR   = safeWilcoxon(sub.PCC_Before, sub.PCC_After);
    pRho = safeWilcoxon(sub.Spearman_Before, sub.Spearman_After);
    pExt = safeWilcoxon(sub.Ext15_Before, sub.Ext15_After);
    nonInfPct = 100 * mean(sub.Delta_PCC >= nonInfMargin, 'omitnan');

    [drM, drL, drH] = bootMedCI(sub.Delta_PCC, nBoot);
    [dsM, dsL, dsH] = bootMedCI(sub.Delta_Spearman, nBoot);
    [dmM, dmL, dmH] = bootMedCI(sub.NegDelta_RMdSE, nBoot);

    ext15B = median(sub.Ext15_Before, 'omitnan');
    ext15A = median(sub.Ext15_After,  'omitnan');
    if isfinite(ext15B) && ext15B > 0
        ext15Pct = 100 * (ext15A - ext15B) / ext15B;
    else
        ext15Pct = NaN;
    end

    rows(end+1, :) = { ...
        g1(g), g2(g), height(sub), ...
        median(sub.PCC_Before, 'omitnan'), median(sub.PCC_After, 'omitnan'), ...
        pR, nonInfPct, ...
        sprintf('%+.4f [%+.4f, %+.4f]', drM, drL, drH), ...
        median(sub.Spearman_Before, 'omitnan'), median(sub.Spearman_After, 'omitnan'), ...
        pRho, ...
        sprintf('%+.4f [%+.4f, %+.4f]', dsM, dsL, dsH), ...
        median(sub.RMdSE_Before, 'omitnan'), median(sub.RMdSE_After, 'omitnan'), ...
        sprintf('%+.4f [%+.4f, %+.4f]', dmM, dmL, dmH), ...
        ext15B, ext15A, ext15Pct, pExt, ...
        median(sub.Ext20_Before, 'omitnan'), median(sub.Ext20_After, 'omitnan'), ...
        median(sub.Cov_Before, 'omitnan'),   median(sub.Cov_After, 'omitnan') ...
    }; %#ok<AGROW>
end

T_sum = cell2table(rows, 'VariableNames', { ...
    groupVars{1}, groupVars{2}, 'N_Pairs', ...
    'Med_PCC_Before', 'Med_PCC_After', 'Wilcoxon_p_PCC', 'NonInferior_Pct', ...
    'Delta_PCC_95CI', ...
    'Med_Spearman_Before', 'Med_Spearman_After', 'Wilcoxon_p_Spearman', ...
    'Delta_Spearman_95CI', ...
    'Med_RMdSE_Before', 'Med_RMdSE_After', 'NegDelta_RMdSE_95CI', ...
    'Med_Ext15_Before', 'Med_Ext15_After', 'Ext15_Change_Pct', 'Wilcoxon_p_Ext15', ...
    'Med_Ext20_Before', 'Med_Ext20_After', ...
    'Med_Cov_Before', 'Med_Cov_After'});
end

function T_sumPW = buildPathwaySummaryTable(T_pw, groupVars, pathwayList, nonInfMargin, nBoot)
% 汇总 8 大代谢通路在 GAUKS 前后的配对表现（直接支撑图 1c）
if isempty(T_pw)
    T_sumPW = table(); return;
end

nG = numel(groupVars);
if nG == 2
    [G, g1, g2] = findgroups(T_pw.(groupVars{1}), T_pw.(groupVars{2}));
else
    [G, g1, g2, g3] = findgroups(T_pw.(groupVars{1}), T_pw.(groupVars{2}), T_pw.(groupVars{3}));
end

rows = {};
for g = 1:max(G)
    sub = T_pw(G == g, :);
    valid = isfinite(sub.PCC_Before) & isfinite(sub.PCC_After);
    subV = sub(valid, :);
    if isempty(subV), continue; end

    pR   = safeWilcoxon(subV.PCC_Before, subV.PCC_After);
    pRho = safeWilcoxon(subV.Spearman_Before, subV.Spearman_After);
    nonInfPct = 100 * mean(subV.Delta_PCC >= nonInfMargin, 'omitnan');
    [drM, drL, drH] = bootMedCI(subV.Delta_PCC, nBoot);
    [dsM, dsL, dsH] = bootMedCI(subV.Delta_Spearman, nBoot);

    if nG == 2
        keyCells = {g1(g), g2(g)};
    else
        keyCells = {g1(g), g2(g), g3(g)};
    end

    rows(end+1, :) = [keyCells, { ...
        height(subV), ...
        median(subV.Cov_Before, 'omitnan'), median(subV.Cov_After, 'omitnan'), ...
        median(subV.PCC_Before, 'omitnan'), median(subV.PCC_After, 'omitnan'), ...
        sprintf('%+.4f [%+.4f, %+.4f]', drM, drL, drH), pR, nonInfPct, ...
        median(subV.Spearman_Before, 'omitnan'), median(subV.Spearman_After, 'omitnan'), ...
        sprintf('%+.4f [%+.4f, %+.4f]', dsM, dsL, dsH), pRho, ...
        median(subV.RMdSE_Before, 'omitnan'), median(subV.RMdSE_After, 'omitnan') ...
    }]; %#ok<AGROW>
end

if isempty(rows)
    T_sumPW = table(); return;
end

T_sumPW = cell2table(rows, 'VariableNames', [groupVars, { ...
    'N_Pairs', 'Med_Cov_Before', 'Med_Cov_After', ...
    'Med_PCC_Before', 'Med_PCC_After', 'Delta_PCC_95CI', 'Wilcoxon_p_PCC', 'NonInferior_Pct', ...
    'Med_Spearman_Before', 'Med_Spearman_After', 'Delta_Spearman_95CI', 'Wilcoxon_p_Spearman', ...
    'Med_RMdSE_Before', 'Med_RMdSE_After'}]);

% 按标准 8 大通路顺序排序
[~, pwOrd] = ismember(T_sumPW.Pathway, pathwayList);
T_sumPW.pwOrd = pwOrd;
if nG == 2
    T_sumPW = sortrows(T_sumPW, {'Species', 'pwOrd'});
else
    T_sumPW = sortrows(T_sumPW, {'Species', 'MethodGroup', 'pwOrd'});
end
T_sumPW.pwOrd = [];
end

function p = safeWilcoxon(xB, xA)
valid = isfinite(xA) & isfinite(xB);
xA = xA(valid);
xB = xB(valid);
d = xA - xB;
if numel(d) < 2 || all(abs(d) < 1e-12)
    p = 1.0;
else
    p = signrank(xB, xA);
end
end

function [medV, lo, hi] = bootMedCI(v, nBoot)
v = v(~isnan(v));
n = numel(v);
if n == 0, medV = NaN; lo = NaN; hi = NaN; return; end
medV = median(v);
idx = randi(n, n, nBoot);
bMeds = median(v(idx), 1);
lo = prctile(bMeds, 2.5);
hi = prctile(bMeds, 97.5);
end