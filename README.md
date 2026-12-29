# ECOMAP

ECOMAP is a MATLAB platform for working with enzyme-constrained genome-scale metabolic models (ecGEMs). It includes a MATLAB API, project tutorials, a native reconstruction GUI and a local web interface. The repository also contains analysis scripts and numerical results for the companion manuscript.

[Reconstruction](scripts/Reconstruction/README.md) · [Calibration](scripts/Calibration/README.md) · [Analysis](scripts/Analysis/README.md) · [Project tutorials](#project-tutorials) · [Manuscript data](#manuscript-data)

![ECOMAP workflow](images/ECOMAP_workflow.png)

## Start in MATLAB

Open the folder containing [setup.m](setup.m) as the MATLAB current folder. Run the following commands to check the active installation and list the available projects.

```matlab
setup
which setup -all
which solveLP
which initCobraToolbox
which gurobi
```

The setup summary reports which functions MATLAB can find. Check that the paths point to the intended installations. Solver licenses, external services and project inputs require separate checks.

| Interface | MATLAB command after setup | Scope |
| --- | --- | --- |
| Project tutorials | `setup('ecYeast')` | Adds the selected workspace to the MATLAB path |
| Native GUI | `startGUI` | Opens **ECOMAP Reconstruction Tool** in the current session if the GUI files are present |
| Local web app | `ecomapWeb('start')` | Starts a Python service and a separate MATLAB Engine session, then opens a browser |

### Requirements

| Component | When needed |
| --- | --- |
| MATLAB | The launchers were checked on Windows with MATLAB R2024b. The GUI warns on releases before R2024a. |
| RAVEN, COBRA and a compatible solver | Model operations. The current PRESTO and OKO implementations expect Gurobi. |
| Parallel Computing Toolbox | Direct parallel `ecFVA` and selected calibration routines |
| Python and MATLAB Engine for Python | Web interface. The checked combination is Python 3.12.3 with MATLAB R2024b. |
| Python scientific packages | Standalone figure and statistics scripts. See [Analysis](scripts/Analysis/README.md). |
| Network access and Docker | Online annotations and container-based predictors, respectively. Predictor weights and images are separate dependencies. |

## Project tutorials

The 13 project Live Scripts are under `projects/<project>/tutorial/`. Select a project before opening a tutorial. For example, from the repository root run

```matlab
setup('ecYeast')
open(fullfile('projects', 'ecYeast', 'tutorial', 'ecYeast_analysis_tutorial.mlx'))
```

| Project | Organism | Tutorials |
| --- | --- | --- |
| [eciML1515](projects/eciML1515/tutorial/) | *Escherichia coli* | Reconstruction, calibration, analysis and design |
| [ecYeast](projects/ecYeast/tutorial/) | *Saccharomyces cerevisiae* | Reconstruction, calibration, analysis and design |
| [eciCW773](projects/eciCW773/tutorial/) | *Corynebacterium glutamicum* | Reconstruction, calibration, analysis and [design](projects/eciCW773/tutorial/eciW773_design_tutorial.mlx) |
| [ecHuman](projects/ecHuman/tutorial/ecHuman_tutorial.mlx) | *Homo sapiens* | Combined tutorial |

`setup` configures shared code. `setup('<project>')` switches the project paths for this checkout. `setup('all')` adds every discovered project and can expose duplicate function names. Use `which functionName -all` to diagnose shadowing.

### Moving or creating a workspace

Each supplied workspace contains a project parameter file, `project.json` and stage directories. Check for absolute paths from a previous machine before running a Live Script. The MATLAB parameter manager caches the last loaded configuration. Pass the manager path explicitly when changing projects.

```matlab
root = fileparts(which('setup'));
name = 'eciML1515';
folder = fullfile(root, 'projects', name);
manager = fullfile(folder, [name 'ParameterManagement.m']);
params = ParameterManager.getParams(manager);
disp(params.projectDir)
disp(folder)
```

If the paths differ, update the project root in the manager and check the paths in `project.json`. Reload the manager after editing it. The [calibration guide](scripts/Calibration/README.md) documents additional data and output paths.

To create a workspace, run `InitializeECOMAPproject('myEcProject', root)` with a new name. This command creates files and changes the MATLAB current folder. Return to the repository root with `cd(root)` before using examples with relative paths.

## Native GUI

Run `setup` from the repository root, then run `startGUI`. The [GUI guide](scripts/GUI/README.md) describes the nine screens and the directories created by the native app. The GUI operates independently of the Python web service.

## Local web app

The [launcher](ecomapWeb.m) looks for Python 3.9–3.12. The [backend requirements](scripts/web/server/requirements.txt) target Python 3.12 and MATLAB Engine 24.2. Use a compatible pair. First startup can install dependencies into `scripts/web/server/.venv/` and take longer while MATLAB Engine starts.

If discovery fails, put the local interpreter path in `scripts/web/server/.ecomap-python`, for example

```ini
python=C:\Path\To\Python312\python.exe
```

Keep virtual environments, interpreter paths, logs, PID files and uploads local to each machine. A copied environment may still reference the previous Python and MATLAB installations.

```matlab
ecomapWeb('start')
ecomapWeb('status')
ecomapWeb('log')
```

The default address is [http://127.0.0.1:8000](http://127.0.0.1:8000). To select another port, run `setenv('ECOMAP_PORT','8765')` before startup. Use `ecomapWeb('stop')` or `ecomapWeb('restart')` only after checking that the configured port belongs to ECOMAP. The launcher can terminate a process occupying that port.

The backend serializes calls through one MATLAB Engine. English is the default language for a new browser profile. The EN and ZH dictionaries must contain identical keys at startup.

**Known limitation.** The home page and project list can load even when the algorithm list fails. The current registry produced an array dimension mismatch in [algorithmRegistry.m](scripts/web/matlab/registry/algorithmRegistry.m) and HTTP 500 on `/api/algorithms` during a local check. The status command checks the service, not every operation.

## Manuscript data

| Location | Contents |
| --- | --- |
| [DLmode_evaluation](DLmode_evaluation/) | Prediction benchmark inputs and evaluation notebooks |
| [Overall_Analysis](projects/Overall_Analysis/) | Cross-project statistics, plot scripts and intermediate results |
| `projects/<project>/models/` | Model files and audit records |
| `projects/<project>/calibration/data/` | Project-specific experimental inputs, including separate test files where available |

The companion workbooks are distributed separately from the source when absent from a checkout. Start with each workbook's README sheet.

| Workbook | Contents |
| --- | --- |
| `Supplementary Data 1.xlsx` | Experimental records and kinetic data sources |
| `Supplementary Data 2.xlsx` | Product-specific prediction summaries |
| `Supplementary Data 3.xlsx` | Numerical source data for figures and supplementary analyses |
| `Supplementary Data 4.xlsx` | Predictor benchmarks, stratified statistics and matched records |

Recomputing statistics from saved tables checks only the downstream analysis. For a reproducibility report, identify the exact code revision, project files, software versions and data archive used. Some scripts write files in the current folder. Work on a copy to preserve archived results.

## Source layout

| Directory | Contents |
| --- | --- |
| [ParameterManagement](scripts/ParameterManagement/) | Workspace creation and parameter loading |
| [Reconstruction](scripts/Reconstruction/) | Model import, topology, annotation and kinetic data integration |
| [Calibration](scripts/Calibration/) | Calibration routines and error metrics |
| [Analysis](scripts/Analysis/) | Flux variability, plotting and Live Scripts |
| [StrainDesign](scripts/StrainDesign/) | Design algorithms and dispatch functions |
| [web](scripts/web/) | Browser client, FastAPI server and MATLAB bridges |
| [utilities](scripts/utilities/) | Shared model structures and file utilities |

## License and citation

See [LICENSE.md](LICENSE.md) for the MIT license. Check the terms for third-party models, datasets and software separately. Cite the specific release or commit used for an analysis and the corresponding data archive when available.
