# Calibration inputs, outputs and checkpoints

This module calibrates enzyme-constrained models against growth, uptake and secretion fluxes, absolute proteomics measurements, and optional 13C flux data. The current implementation includes local and multi-condition sensitivity tuning, Bayesian calibration, GAUKS, PRESTO, and the sluice-parameter representation.

[Project overview](../../README.md) · [Model import](../Reconstruction/README.md) · [Analysis and figure sources](../Analysis/README.md)

The [project tutorials](../../README.md#project-tutorials) contain organism-specific examples. The sections below describe the input files and method interfaces. Use the matching tutorial to identify the settings for a particular project.

## Methods

| Method | Entry point | Objective | Principal requirement |
| --- | --- | --- | --- |
| Single-condition sensitivity | `sensitivityTuning` | Iteratively increase growth-limiting kcat values until a target growth rate is approached | `solveLP` |
| Multi-condition sensitivity | `MulticonditionsensitivityTuning` | Sequentially calibrate multiple carbon-source and oxygen conditions and record each kcat change | `UnconstrainedMaxGrowth.tsv` |
| Bayesian calibration | `Bayesian/bayesianTuning` | Evaluate sampled kcat sets against constrained growth, unconstrained growth, and optional 13C data | Parallel evaluation and state files |
| GAUKS | `GAUKS` | Calibrate exchange-reaction `Umin` values and protein costs on a preconstructed sluice representation | GEM, ecModel, and `UnconstrainedMaxGrowth.tsv` |
| PRESTO | `PRESTO/PRESTO` and project launch functions | Correct kcat values using absolute proteomics and growth measurements | COBRA, Gurobi, and proteomics data |
| Evaluation | `calculateCalibrationRMSE` | Report constrained-growth, unconstrained-growth, 13C, and aggregate RMSE values | The Bayesian data directory |

`applySluiceStructure`, `extractSluiceParams`, `setSluiceParams`, and `setUmin` construct and manage the sluice representation. `GAUKS` assumes that this structure has already been applied.

## Environment and project parameters

```matlab
cd('C:\path\to\ECOMAP')
setup
```

RAVEN Toolbox, COBRA Toolbox, and a functional LP/QP solver are required. The PRESTO preparation code selects Gurobi by default. Bayesian and multi-condition procedures may use Parallel Computing Toolbox.

Load project parameters as follows:

```matlab
root = fileparts(which('setup'));
manager = fullfile(root, 'projects', 'eciML1515', ...
    'eciML1515ParameterManagement.m');
params = ParameterManager.getParams(manager);

params.projectDir     = fullfile(root, 'projects', 'eciML1515');
params.calibrationDir = fullfile(params.projectDir, 'calibration');
params.analysisDir    = fullfile(params.projectDir, 'analysis');

% These fields are required by several calibration functions but are not
% currently defined by the default parameter template.
params.dataDir        = fullfile(params.calibrationDir, 'data');
params.outputDir      = params.analysisDir;
```

`bayesianTuning`, `GAUKS` and `MulticonditionsensitivityTuning` read from `calibrationDir/data/`. `calculateCalibrationRMSE` defaults to `dataDir` when no base path is supplied. Some other helpers also read `dataDir` or `outputDir`. Passing an edited `params` structure to a function leaves the cached manager unchanged.

## Data organization and formats

```text
projects/<project>/calibration/
├── data/
│   ├── BayesianGrowthRates.tsv
│   ├── test_BayesianGrowthRates.tsv  # Held-out records where available
│   ├── UnconstrainedMaxGrowth.tsv
│   ├── 13CFluxdata.tsv
│   ├── test_13CFluxdata.tsv          # Held-out flux data where available
│   ├── abs_proteomics.tsv
│   ├── growth_rates.tsv
│   ├── csource.tsv
│   ├── total_protein.tsv
│   └── paxDB.tsv
├── growthdata/                 # Project-specific source measurements
└── PRESTO_Results/             # PRESTO outputs
```

The files available vary by project. The table below counts data rows in the supplied growth TSV files, excluding headers.

| Project | `BayesianGrowthRates.tsv` | `test_BayesianGrowthRates.tsv` | Supplementary Data 1 |
| --- | ---: | ---: | --- |
| [eciML1515](../../projects/eciML1515/calibration/data/) | 54 | 14 | Data S1 |
| [ecYeast](../../projects/ecYeast/calibration/data/) | 29 | 9 | Data S4 |
| [eciCW773](../../projects/eciCW773/calibration/data/) | 13 | 4 | Data S8 |

Data S4 labels 40 yeast records as training. Eleven have no reported uptake value. The constrained training TSV contains the remaining 29. Keep the record identifiers and split labels when comparing archived tables. Equal row counts alone cannot establish record-level agreement.

### `BayesianGrowthRates.tsv`

Each row describes one condition, with the first column used as a row identifier. The current project data use the following logical organization:

```text
Substrate, Uptake, biomass, measured exchange reactions, OxAvail, Media
```

`Substrate` contains an exchange-reaction identifier. `OxAvail` uses `aerobic`, `anaerobic`, or `limited`. Reaction columns must match identifiers in the model; unavailable measurements should be represented by `NaN`.

### `UnconstrainedMaxGrowth.tsv`

This table is organized similarly to `BayesianGrowthRates.tsv`. The present multi-condition and GAUKS implementations also access columns 1, 3, 9, and 11 by position. Do not reorder the columns in the supplied project template: column 1 is the substrate exchange reaction, column 3 is the target growth rate, and column 11 is the oxygen condition.

### `13CFluxdata.tsv`

The recommended format is:

```text
Type  RxnName  Carbon  Direction  Cond1  Cond2 ...
```

- Rows with `Type=constraint` define biomass objectives and exchange bounds.
- Rows with `Type=flux` define 13C flux measurements. `RxnName` may contain one reaction or a grouped expression such as `{r1;r2}`.
- `Direction` uses expressions such as `{1;-1}` for grouped reactions.
- Condition-column names must begin with `Cond`.

The loader retains a legacy-format fallback, but new projects should use the explicit `Type` format.

### PRESTO inputs

| File | Organization in the current projects |
| --- | --- |
| `abs_proteomics.tsv` | UniProt or protein identifiers by row, experimental conditions by column, absolute abundance as values |
| `growth_rates.tsv` | Two columns containing condition identifiers and experimental growth rates |
| `csource.tsv` | Exchange reactions by row, conditions by column, uptake or secretion fluxes as values |
| `total_protein.tsv` | Two columns containing condition identifiers and total protein content |
| `paxDB.tsv` | Optional reference protein-abundance data |

Condition identifiers and protein identifiers must be consistent across the PRESTO inputs.

## Method reference

### 1. Prepare the model

The model should contain:

- `enzymeConstraints.kcat`
- `enzymeConstraints.rxns`
- consistent `S`, `lb`, `ub`, and `c` fields
- valid `bioRxn` and `c_source` parameter values

After changing kcat values, call `UpdateSmatrix` to synchronize the enzyme-constraint coefficients.

### 2. Optional sensitivity calibration

```matlab
[modelTuned, changes] = sensitivityTuning( ...
    ecModel, 0.74, 5, {}, true, params);
```

The multi-condition entry point is:

```matlab
[modelTuned, summary, changes] = ...
    MulticonditionsensitivityTuning(ecModel, 5, params);
```

The multi-condition procedure returns and, when configured, writes:

- `MultiCondition_Summary.tsv`
- `MultiCondition_KcatChanges.tsv`

### 3. Bayesian calibration

[bayesianTuning.m](Bayesian/bayesianTuning.m) accepts 14 arguments. The first ten cover the model, three dataset flags, checkpointing, iteration and sampling settings, and optional initial values. The final four arguments are `rmseMode`, `modelname`, `parameters` and `aggregationMode`. In particular, argument 11 is a mode string. Older calls that put the parameter structure there are incompatible.

The default error mode is `flux`. The alternative is `carbon`. The two aggregation modes are `conditionWeighted` (JA, default) and `datasetEqual` (JB). These internal choices are distinct from the unweighted metrics reported by modality.

When checkpointing is enabled, the function can resume from an existing file in `params.calibrationDir` or the optional `params.bayesianStateDir`. The filename follows `<modelname>_bayesianState_<modeTag>_<stateMode>_<aggregationMode>.mat`. Record the input revision alongside the checkpoint, since the name alone cannot identify a change in the source data.

### 4. GAUKS

[GAUKS.m](GAUKS.m) returns aerobic and anaerobic model structures and a summary table. Its signature includes the model pair, GEM biomass identifier, anaerobic flag and parameters, followed by two optional arguments. The source header documents the representation it expects. See [Analysis](../Analysis/README.md) for the distinction between paired summaries and the figure statistics.

### 5. PRESTO

The low-level `PRESTO` function receives a model cell array, experimental growth rates, a protein-abundance matrix, and optional correction parameters. Project workflows should preferentially use `startPRESTOproject` or `startPRESTO` to prepare these inputs from the project configuration. Before execution, confirm that:

- `params.PRESTO.ncpu`, `nIter`, `epsilon`, `lambda`, and `theta` are defined;
- condition identifiers agree across all four TSV inputs;
- COBRA is configured with a functional Gurobi LP solver; and
- the protein prefixes in the ecModel agree with the PRESTO configuration.

## Web bridges

See the [web interface status](../../README.md#local-web-app) for the current registry limitation.

| Operation | Bridge | Optimization class |
| --- | --- | --- |
| Apply sluice structure | `mdpApplySluice` | None |
| Initialize kcat repository | `mdpKcatRepoInit` | None |
| Sensitivity tuning | `mdpSensitivityTuning` | Underlying LP operations |
| GAUKS | `mdpGauks` | LP |
| Bayesian calibration | `mdpBayesian` | LP and parallel sample evaluation |
| PRESTO | `mdpPresto` | QP/LP |

Web jobs map MATLAB failures to the common bridge catalogue, including `err_no_proteomics`, `err_sluice_data`, `err_presto_data`, and `err_gurobi_license`.

## Troubleshooting

### `Reference to non-existent field 'dataDir'` or `outputDir`

Define the aliases shown under “Environment and project parameters.” The current `Template.m` defines stage directories but does not define these two fields.

### Target, biomass, or carbon-source reactions cannot be found

`params.bioRxn`, `params.c_source`, the `Substrate` entries, and all flux-column names must use reaction identifiers present in the model.

### Multi-condition results appear misaligned

Retain the column ordering of the supplied `UnconstrainedMaxGrowth.tsv` template. The current multi-condition and GAUKS implementations use both variable names and fixed column indices.

### Bayesian calibration resumes an obsolete run

Inspect and relocate the relevant `*_bayesianState_*.mat` file. These files contain model-specific sampling state and should not be shared across models or datasets.

### PRESTO or Gurobi fails

Verify the Gurobi MATLAB interface, license, and COBRA solver configuration. Alternative LP solvers may support other ECOMAP procedures, but the current PRESTO preparation explicitly selects `gurobi`.
