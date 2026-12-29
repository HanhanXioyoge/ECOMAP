# Model analysis and figure sources

Use the MATLAB functions here to inspect a model or plot numerical results. The manuscript figures also use project-specific scripts under [Overall_Analysis](../../projects/Overall_Analysis/). To check a reported number, start with the corresponding table and script below.

[Project overview](../../README.md) · [Calibration inputs](../Calibration/README.md)

## Manuscript results

| Result | Folder under `projects/Overall_Analysis/` | Source or script |
| --- | --- | --- |
| Fig. 4 | [train_and_test](../../projects/Overall_Analysis/train_and_test/) | `Fig4__FluxJB.py` |
| Fig. 5a–f and Fig. S11 | [GAUKS](../../projects/Overall_Analysis/GAUKS/) | `Q1.py` reads `GAUKS_Combined_Results.xlsx` and `GAUKS_Growth_Experiment_RMSE_Analysis.xlsx` |
| Fig. 5g–h and Fig. S14 | [protein](../../projects/Overall_Analysis/protein/) | `run_Q3_clustered_stats.py` reads `GAUKS_Proteome_Audit.xlsx` and writes `Q3_Clustered_Stats_Summary.xlsx` |
| Fig. 5i | [Calibration_structure](../../projects/Overall_Analysis/Calibration_structure/) | `plot_Fig5i_Order_Permutation.py` |
| Flux variability and overflow figures | [fva_and_overflow_simulation](../../projects/Overall_Analysis/fva_and_overflow_simulation/) | `plot_ecoli_4figs.m` and `plot_yeast_4figs.m` |
| Figs. S12–S13 | [flux_VS_carbon](../../projects/Overall_Analysis/flux_VS_carbon/) | `plot_Q2_revision_figures.py` prefers `Q2_raw_metrics.xlsx` when present and otherwise reads `Q2_raw_metrics.csv` |

The Python statistics and plotting scripts use NumPy, pandas, SciPy, Matplotlib and Excel support such as openpyxl. Check each script's paths first. Run scripts with relative filenames from a copy of their own folder to avoid overwriting archived outputs. The web server environment has a different dependency list.

For Fig. 5e–f, `Q1.py` plots existing confidence limits from `SpeciesSummary`. A star marks an active group whose 95% bootstrap interval excludes zero. Panels c and d use paired Wilcoxon tests. The proteomics summary uses experimental conditions as the resampling unit.

## MATLAB files

| File | Type | Purpose |
| --- | --- | --- |
| `ecFVA.m` | Function | Perform FVA on a GECKO 3-style ecModel and map the result to the reaction order of its GEM counterpart |
| `plotEcFVA.m` | Function | Plot cumulative distributions of flux-variability ranges for one or more models |
| `plotMultiECDF_Log10.m` | Function | Plot log10 empirical cumulative distributions and median guides for multiple datasets |
| `plotRMSEBar.m` | Function | Produce sortable, publication-oriented RMSE bar plots |
| `plotSciPie.m` | Function | Summarize categorical data and generate a scientific-color pie chart |
| `chemostat_batch_simulation.mlx` | Live Script | Chemostat and batch-culture simulation |
| `overflow_metabolism.mlx` | Live Script | Overflow-metabolism analysis |
| `kcat_up.mlx` | Live Script | kcat adjustment and result inspection |

## Dependencies

- Run `setup` from the repository root.
- RAVEN Toolbox and a model-toolbox environment providing `solveLP`, `setParam`, and `mapRxnsToConv`.
- A functional LP solver.
- The direct `ecFVA` implementation creates a parallel pool and calls `progressbar`. It therefore requires Parallel Computing Toolbox and a resolvable `progressbar` implementation. If this parallel path fails, the web bridge attempts a serial FVA implementation.

## ecFVA

### Inputs and outputs

```matlab
[minFlux, maxFlux] = ecFVA(ecModel, gemModel);
```

- `ecModel`: a GECKO 3-style enzyme-constrained model containing reactions, stoichiometry, bounds, an objective, and the relevant `ec` or enzyme-constraint structures.
- `gemModel`: the corresponding unconstrained GEM. The final outputs are mapped to the order of `gemModel.rxns`.

The function consolidates reaction variants with `_REV` and `_EXP_n` suffixes and prevents enzyme-usage reactions from contaminating the final GEM-level mapping. The returned `minFlux` and `maxFlux` vectors are aligned with `gemModel.rxns`.

### Example with the supplied iML1515 files

```matlab
setup

ecData = load('projects/eciML1515/models/eciML1515-integrated.mat');

ecModel = ecData.eciML1515_integrated;

root = fileparts(which('setup'));
manager = fullfile(root, 'projects', 'eciML1515', ...
    'eciML1515ParameterManagement.m');
params = ParameterManager.getParams(manager);
params.modelsDir = fullfile(root, 'projects', 'eciML1515', 'models');

gemModel = loadModel('iML1515.xml', 'TRADITION', params.modelsDir, params);
[minFlux, maxFlux] = ecFVA(ecModel, gemModel);
plotEcFVA(minFlux, maxFlux);
```

Other MAT files may use different variable names. Check `whos('-file', filename)` before selecting a field.

### Multi-model comparison

Provide one result per column:

```matlab
allMin = [minFluxModelA, minFluxModelB];
allMax = [maxFluxModelA, maxFluxModelB];
plotEcFVA(allMin, allMax);
```

Such a comparison is meaningful only if all columns have already been mapped to the same reaction ordering.

## Visualization utilities

### Multiple empirical cumulative distributions

```matlab
out = plotMultiECDF_Log10( ...
    {kcatBefore, kcatAfter}, ...
    {'Before', 'After'}, ...
    'Title', 'kcat distribution', ...
    'XLabel', 'kcat (s^{-1})');
```

Input may be a cell array or a numerical matrix with one dataset per column. The result structure contains the figure, axes, line objects, filtered data, and the 50th-percentile intersection for each group.

### RMSE bar plot

```matlab
out = plotRMSEBar( ...
    {'Initial', 'Bayesian', 'PRESTO'}, ...
    [0.31, 0.18, 0.12], ...
    'Sort', 'descend', ...
    'YLabel', 'RMSE');
```

### Categorical pie chart

```matlab
[fig, ax, stats] = plotSciPie(kcatSources, ...
    'Title', 'kcat source', ...
    'Order', 'descend', ...
    'LabelMode', 'name+percent+count');
```

`stats` contains `Category`, `Count`, and `Percent` and can be exported as a table.

## Web analysis interfaces

These entries describe the MATLAB bridges. Check the [web interface status](../../README.md#local-web-app) before using the browser.

The web analyses are not identical to the standalone functions in this directory:

| Bridge | Input | Output |
| --- | --- | --- |
| `mdpEcFva` | ecModel identifier, target reaction, fraction of optimum | `fva_table`, `bar_chart` |
| `mdpKnockout` | ecModel identifier, a gene list or `all`, and a carbon-source reaction | `knockout_table`, `heatmap` |
| `mdpProteinAnalysis` | ecModel identifier and `subsystem`, `compartment`, or `gene` grouping | `usage_table`, `pie_data` |

Important methodological details are:

- `mdpEcFva` uses a default fraction of 0.9 and attempts a serial loop if parallel `ecFVA` fails.
- `mdpKnockout` reports `growth_ratio`, defined as the absolute post-deletion biomass flux divided by the wild-type biomass flux.
- `mdpProteinAnalysis` groups kcat weights as a proxy for enzyme demand. It is not a rigorous proteomics quantification based on solved enzyme-usage fluxes.

Publications and reports should identify the exact entry point and statistical definition used.

## Live Scripts

```matlab
setup
open('scripts/Analysis/chemostat_batch_simulation.mlx')
```

The [yeast analysis tutorial](../../projects/ecYeast/tutorial/ecYeast_analysis_tutorial.mlx) is specific to its workspace. The Live Scripts here may contain project-specific model names, reaction identifiers, and file paths. Before execution, inspect the input cells for:

- the project root and model artifacts;
- biomass, carbon-source, and product reaction identifiers;
- experimental-data paths; and
- output directories for figures and tables.

## Output management

Store analysis results under:

```text
projects/<project>/analysis/
```

Record the model artifact, parameters, and reaction identifiers used for each result. For computationally intensive procedures such as FVA, retain both the numerical output and the plotting code rather than only the rendered figure.

## Troubleshooting

### `Undefined function 'progressbar'`

Confirm that RAVEN or the relevant utility directory is on the MATLAB path. Alternatively, use the web bridge, which attempts a serial implementation when parallel FVA fails.

### ecFVA mapping fails

Verify that the ecModel and GEM originate from the same network and that `mapRxnsToConv` recognizes their reaction identifiers. If the two models were renamed or modified independently, construct an explicit reaction mapping before comparison.

### The parallel pool cannot be started

The direct `ecFVA` implementation calls `parpool` and `parfor`. Confirm that Parallel Computing Toolbox is available, use the web serial fallback, or implement a dedicated serial loop for the local analysis.

### Empty groups, NaN values, or invalid logarithmic axes

Remove `NaN` and `Inf` values before plotting, and ensure that log10 ECDF inputs are positive. `plotEcFVA` ignores approximately zero-flux reactions, but multiple models must still share the same row ordering.
