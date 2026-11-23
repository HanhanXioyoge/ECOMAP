% Reproduce the audit solver for one eciML1515 PRESTO condition and isolate
% the two saved GAUKS model changes. Run from the ECOMAP repository root.
repoRoot = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
cd(repoRoot);
parts = load('projects/eciML1515/models/eciML1515_models_part1.mat', 'models_part1');
base = parts.models_part1.PRESTO;
gauks = parts.models_part1.PRESTO_GAUKS;
opts = detectImportOptions('projects/eciML1515/calibration/data/csource.tsv', ...
    'FileType', 'text', 'Delimiter', '\t');
opts.VariableNamingRule = 'preserve';
cs = readtable('projects/eciML1515/calibration/data/csource.tsv', opts);
condition = 'GLC_CHEM_mu=0.11_V';
mu = 0.11;
rxn = 'EX_glc__D_e';
pool = 'prot_pool_exchange';

variants = {base, gauks, gauks, gauks};
names = {'Before', 'After', 'After_basal_restored', 'After_Xi_restored'};
ib = find(strcmp(gauks.rxns, [rxn '_basal']));
ie = find(strcmp(gauks.rxns, [rxn '_extended']));
ip = find(strcmp(gauks.mets, 'prot_pool'));
variants{3}.lb(ib) = base.lb(ib);
variants{4}.S(ip, ie) = base.S(ip, ie);

fprintf('solveLP: %s\n', which('solveLP'));
baseFlux = [];
for v = 1:numel(variants)
    m = variants{v};
    isGauks = v ~= 1;
    namesRxn = string(m.rxns);
    isUsage = startsWith(namesRxn, 'usage_prot_') & ~contains(namesRxn, 'prot_pool');
    m.lb(isUsage) = min(m.lb(isUsage), -1000);
    m.ub(isUsage) = 0;
    ipool = find(namesRxn == pool, 1);
    m.lb(ipool) = min(m.lb(ipool), -1e5);
    m.ub(ipool) = 0;
    for k = 1:height(cs)
        rBase = string(cs{k,1});
        allowUptake = cs.(condition)(k) < 0;
        idStd = find(namesRxn == rBase, 1);
        idRev = find(namesRxn == rBase + '_REV', 1);
        idBas = find(namesRxn == rBase + '_basal' | namesRxn == rBase + '_REV_basal', 1);
        idExt = find(namesRxn == rBase + '_extended' | namesRxn == rBase + '_REV_extended', 1);
        if isGauks && (~isempty(idBas) || ~isempty(idExt))
            if allowUptake
                if ~isempty(idStd), m.lb(idStd) = -1000; end
                if ~isempty(idExt), m.lb(idExt) = -1000; m.ub(idExt) = 0; end
            else
                if ~isempty(idStd), m.lb(idStd) = 0; end
                if ~isempty(idBas), m.lb(idBas) = 0; end
                if ~isempty(idExt), m.lb(idExt) = 0; m.ub(idExt) = 0; end
            end
        elseif ~isempty(idRev)
            m.ub(idRev) = double(allowUptake) * 1000;
        elseif ~isempty(idStd)
            if allowUptake, m.lb(idStd) = -1000; else, m.lb(idStd) = 0; end
        end
    end
    bio = find(namesRxn == 'biomass', 1);
    m.lb(bio) = mu;
    m.ub(bio) = mu;
    m.c(:) = 0;
    m.c(ipool) = 1;
    sol = solveLP(m, 0);
    if isempty(sol) || sol.stat ~= 1 || isempty(sol.x)
        fprintf('%s: infeasible, stat=%g\n', names{v}, sol.stat);
        continue;
    end
    idx = find(namesRxn == rxn, 1);
    usage = sol.x(isUsage);
    if v == 1
        baseFlux = sol.x;
    else
        fprintf('  vs Before: maxFluxDiff=%.12g changedUsage=%d sumAbsUsageDiff=%.12g\n', ...
            max(abs(sol.x - baseFlux)), nnz(abs(sol.x(isUsage) - baseFlux(isUsage)) > 1e-9), ...
            sum(abs(sol.x(isUsage) - baseFlux(isUsage))));
    end
    fprintf('%s: pool=%.12g glc=%.12g basal=%.12g extended=%.12g active=%d sumUsage=%.12g\n', ...
        names{v}, sol.x(ipool), sol.x(idx), sol.x(ib), sol.x(ie), ...
        any(sol.x(endsWith(namesRxn,'_extended')) < -1e-9), sum(abs(usage)));
end
