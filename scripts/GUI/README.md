# ECOMAP Reconstruction Tool

This optional MATLAB desktop app provides nine screens for model reconstruction. It opens in the active MATLAB session and does not require the Python web backend.

[Project overview](../../README.md) · [Reconstruction reference](../Reconstruction/README.md) · [Web interface](../../README.md#local-web-app)

## Check availability

Check that `scripts/GUI/` contains `startGUI.m`, `launchReconstructionGUI.m` and `Core/ReconstructionApp.m` before troubleshooting MATLAB paths.

## Directory structure

```text
scripts/GUI/
├── Core/
│   ├── ReconstructionApp.m       # Main application class
│   └── DockerChecker.m           # Docker installation and daemon checks
├── Utils/
│   ├── ModelStats.m              # Model-statistics presentation
│   └── FilterReport.m            # Reaction-filter report presentation
├── launchReconstructionGUI.m     # Primary launch entry point
├── startGUI.m                    # Convenience wrapper
└── test_gui.m                    # Legacy widget test that exits MATLAB
```

Use `startGUI` for the application. The legacy `test_gui.m` creates a test figure, uses a machine-specific path and calls `exit`.

## Requirements

- MATLAB. The launcher reports a compatibility warning for releases earlier than R2024a.
- A successful `setup` call from the repository root.
- RAVEN Toolbox, COBRA Toolbox, and a functional solver.
- Docker Desktop only for CatPred, DLKcat, or UniKP prediction.
- The required predictor images, model assets, and wrapper functions. Docker availability alone does not constitute a complete prediction environment.

## Launching the interface

Open the repository root in MATLAB and run

```matlab
setup
which startGUI
which ReconstructionApp
startGUI
```

The window title is **ECOMAP Reconstruction Tool**. The initial screen is **Initialize Project**. The wrapper calls `launchReconstructionGUI`, so running both entry points will open two windows.

## Screen order and files

| Steps | Sidebar labels |
| --- | --- |
| 1–3 | Initialize Project → Configure Parameters → Import Model |
| 4–6 | Model Conversion → Fill ecModel Info → kcat Prediction |
| 7–9 | Integrate kcat → Growth Rate Solution → Save Model |

**Project Path** names an existing parent directory. The GUI combines it with **Project Name** unless the path already ends in that name. For a new project, the native app creates the following directories.

```text
<parent>/<project>/
├── data/
│   └── kcatData/
├── models/
└── analysis/
```

This layout differs from the stage folders used by `InitializeECOMAPproject`. Check the saved paths before opening a GUI project in another interface. When a folder already exists, the GUI warns and may continue without creating the missing subfolders. Its current path check expects a Windows backslash.

## Enzyme-constraint parameters

| Parameter | Definition | GUI default |
| --- | --- | --- |
| `sigma` | Mean enzyme saturation | 0.5 |
| `Ptot` | Total protein content in g/gDCW | 0.55 |
| `f` | Mass fraction of total protein assigned to enzymes | 0.55 |

The protein budget depends jointly on these parameters. The default values initialize the interface and should not be interpreted as universal biological constants; use organism-specific literature or experimental estimates.

## ecModel topologies

| Type | Representation |
| --- | --- |
| `basic` | Irreversible splitting and protein-pool bookkeeping |
| `isozyme` | The basic representation with isozyme expansion |
| `integrated` | Enzyme pseudo-metabolites and usage reactions for complete enzyme coupling and downstream growth validation |

## Docker diagnostics

Docker can be checked independently from the MATLAB command window:

```matlab
result = DockerChecker.checkDocker();
disp(result)
```

This diagnostic verifies only the Docker command and daemon. Prediction buttons subsequently call `CatPred`, `DLKcat`, or `UniKP`; prediction can still fail if a wrapper function, image, or model asset is unavailable.

## MATLAB GUI versus web interface

| MATLAB GUI | Web interface |
| --- | --- |
| Runs in the active MATLAB session | Uses a FastAPI backend and a separate MATLAB Engine |
| Focuses on reconstruction | Covers projects, reconstruction, calibration, analysis, and strain design |
| Does not require the Python web environment | Requires a Python virtual environment and MATLAB Engine for Python |
| Supports interactive inspection of MATLAB variables | Provides a consistent browser workflow and job-result presentation |

## Troubleshooting

### `Undefined function 'ReconstructionApp'`

Run `setup` from the repository root before calling `launchReconstructionGUI`. The launcher then adds all GUI subdirectories to the path.

### MATLAB version warning

The application continues to launch after the warning, but component behavior or layout may be incompatible. The current launcher is optimized for R2024a and later.

### Docker is available but the predictor function is missing

The Docker diagnostic does not install ECOMAP predictor wrappers. Inspect `scripts/external_kcat_prediction/`, the required images, and model weights, and confirm that the relevant functions are on the MATLAB path.

### Model conversion fails

Confirm that the input is a supported XML, JSON, or YAML model and contains valid reactions, metabolites, genes, and gene–reaction rules. Also verify organism and UniProt parameters and `reconstructionDir`.

### Parameters or output paths refer to another computer

Existing parameter-management files may contain absolute paths. After moving the repository, select the project path again in the GUI or update `<project>ParameterManagement.m` directly.
