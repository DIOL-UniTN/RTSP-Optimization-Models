# RTSP Optimization

This repository contains the code, benchmark instances, and supplementary material for the paper _Comparing Optimization Models for Radiotherapy Scheduling_.

The repository includes:

- optimization models and heuristics for the radiotherapy scheduling problem
- benchmark instances in `data/` and `pickle_data/`
- experiment outputs and analysis artifacts

## Repository Structure

```text
RTSP_optimization/
├── main.py
├── rtsp_optimization/          # Command-line interface and helper utilities
├── data/                       # Raw benchmark-generation data
├── pickle_data/                # Pickled benchmark instances used in the experiments
├── solutions/                  # Solution files and summary CSV outputs
├── SimulatedAnnealing/         # Simulated annealing methods
├── BatchSimulatedAnnealing/    # Daily batch simulated annealing methods
├── Heuristic.py                # First Fit and Best Fit heuristics
├── IP_solver.py                # Offline IP with OR-Tools
├── IP_solver_CPLEX.py          # Offline IP with CPLEX Python API
├── CG_solver.py                # Offline column generation with OR-Tools
├── CG_solver_CPLEX.py          # Offline column generation with CPLEX Python API
├── batch_IP_solver.py          # Daily batch IP with OR-Tools
├── batch_IP_solver_CPLEX.py    # Daily batch IP with CPLEX Python API
├── batch_CG_CPLEX.py           # Daily batch column generation with CPLEX Python API
├── environment.yml
├── environment_CPLEX.yml
├── _MIC__online_heuristic_modified_bpp.pdf
└── submission_71_SupplementaryMaterials.pdf
```

## Installation

Two conda environment files are provided:

- `environment.yml` for OR-Tools, heuristics, plotting, and most experiments
- `environment_CPLEX.yml` for experiments that use the CPLEX Python API

Example:

```bash
conda env create -f environment.yml
conda activate ortools-cplex
```

For CPLEX-based experiments, install IBM CPLEX first and then create the dedicated environment:

```bash
conda env create -f environment_CPLEX.yml
```

## Usage

The main entrypoint is:

```bash
python main.py --help
```

The same interface can also be invoked as:

```bash
python -m rtsp_optimization.cli --help
```

If you want to use the repository as a local Python package, install it from the repository root:

```bash
pip install -e .
```

Then you can run the CLI as:

```bash
python -m rtsp_optimization.cli --help
```

### Example Commands

Run the OR-Tools offline IP solver on a single instance:

```bash
python main.py -g 16_2 -i 0 -o 1 -f ortools_CPLEX
```

Run the First Fit heuristic:

```bash
python main.py -g 16_2 -i 0 -o 1 -f heuristic_FF
```

Run the Best Fit heuristic:

```bash
python main.py -g 16_2 -i 0 -o 1 -f heuristic_BF
```

Run all 20 instances for a given dataset code:

```bash
python main.py -g 16_2 -o 1 -f heuristic_FF --all
```

Write outputs to a custom results folder:

```bash
python main.py -g 16_2 -i 0 -o 1 -f heuristic_FF --results-dir results_public
```

### Available Methods

The command-line interface exposes the following method names:

- `heuristic_FF`
- `heuristic_BF`
- `ortools_CPLEX`
- `python_CPLEX`
- `ortools_CG`
- `python_CPLEX_CG`
- `batch_ortools_SAT`
- `batch_ortools_CPLEX`
- `batch_python_CPLEX`
- `batch_CG_CPLEX`
- `simulatedAnnealing`
- `simulatedAnnealingAblation`
- `simulatedAnnealingWeekly`
- `simulatedAnnealingReal`
- `simulatedAnnealingDaily`
- `simulatedAnnealingReheat`
- `statistics_SA`

## Data And Outputs

The repository contains both source material and generated artifacts:

- `data/` and `pickle_data/` contain the benchmark inputs
- `solutions/` contains serialized solutions and summary CSV files
- `Averages/`, `Std/`, `scatter_plots/`, `scatter_plots_obj/`, `box_plots/`, `Parallel_plots/`, and `AblationBoxPlot/` contain generated analysis outputs

## Citation

If you use this repository, please cite:

```bibtex
@article{migliorecomparing,
  title={Comparing Optimization Models for Radiotherapy Scheduling},
  author={Migliore, Chiara Camilla Rambaldi and Stanicel, David and Roveri, Marco},
  url={https://hdl.handle.net/11572/483870}
}
```
