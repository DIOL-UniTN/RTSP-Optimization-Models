# First Fit and Best Fit Heuristics for Radiotherapy Scheduling

## Abstract
The Radiotherapy Scheduling Problem (RTSP) involves determining an optimal schedule for patients undergoing radiation treatments, a task that has a massive impact on clinical outcomes given the central role of radiotherapy in cancer care. The daily batch approach--which consists of scheduling all the newly arrived patients together at the end of each day--modelled with Integer Linear Programming, is currently one of the most effective methods for the RTSP. However, this kind of formulation requires substantial computational resources in terms of time and memory. Here, we address these limitations by developing two novel greedy heuristics (named RTSP First Fit and RTSP Best Fit) and use them as constructive heuristics for a Simulated Annealing (SA) approach to optimize the scheduling. The proposed methods--the heuristics alone and their combination with SA--are evaluated on a publicly available dataset against an integer linear program formulation solved with two different state-of-the-art exact solvers. Evaluation metrics include six scheduling objectives capturing patient waiting times, preference satisfaction, and changes in linear accelerator assignment (aggregated in four different weight configurations), solving time, and memory consumption. The results show that the novel heuristics achieve solutions close to those of exact methods, while dramatically reducing runtime and memory usage; furthermore, when combined with SA, they further improve the solution quality while maintaining low runtime and memory usage.

## Installation CPLEX Python API
To install the conda environment for CPLEX Python API, first download CPLEX 22.1.1, then run:

```bash
./cplex_studio2211.linux_x86_64.bin 
chmod +x cplex_studio2211.linux_x86_64.bin
```

To install the conda environment run:

```bash
conda env create -f environment_CPLEX.yaml
```

You may have problems installing the CPLEX Python API, try running in the created conda env:

```bash
cd ../ILOG/CPLEX_Studio2211/
cd python/
python setup.py install
```

if you still have problems you can also try:

```bash
pip install /your-local-folder/ILOG/CPLEX_Studio2211/cplex/python/3.10/x86-64_linux
```

## Installation OR-Tools - Heuristics
To install the conda environment for using OR-Tools framework and the heuristics run:

```bash
conda env create -f environment.yaml
```

## Main Usage
To launch the experiments the `main.py` file must be executed. It accepts several command-line options described below

```python
python main.py [options]
```

### Command-line Options

The `main.py` script accepts the following parameters:

- `-g`: A "code" indicating {lambda}_{window}, for example "16_2"
- `-i`: Instance number (from 0 to 19)
- `-o`: Number of the objective combination (from 1 to 4)
- `-t`: Time limit
- `-s`: Seed
- `-f`: Solver and function to use

If SA is used, additional parameter can be used:
- `-he`: The heuristics from which taking the starting solution
- `-temp`: Temperature
- `-a`: Cooling factor
- `-k`: k_max
- `-tdm`: maximum number of days $j$ to shift in the Shift Time Window (m0) move, sampled as $j \gets randomInt(1, tdm)$
- `-tsm`: maximum number of time windows $k$ to shift per day in the Shift Time Window (m0) move, sampled as $k \gets randomInt(1, tsm)$
- `-mdm`: maximum number of days $j$ to shift in the Shift Machine (m1) move, sampled as $j \gets randomInt(1, mdm)$
- `-msm`: maximum number of machine $m$ to shift per day in the Shift Machine (m1) move, sampled as $m \gets randomInt(1, msm)$
- `-sht`: probability of applying Shift Time Window (m0)
- `-shm`: probability of applying Shift Machine (m1)
- `-swt`: probability of applying Swap Time Windows (m2)
- `-swm`: probability of applying Swap Machines (m3)
- `-shd`: probability of applying Shift Start Day (m4)

### Example Usage

```python
python main.py -g 16_2 -i 0 -o 1 -t 3600 -s 198743 -f batch_python_CPLEX
```

This will run the daily batch CPLEX solver (through Python API) on instance 0 for lambda=16 and window=2, with seed=198743 and a time limit of one hour.

### Experiments and Measurements

For each instance and solver, the following metrics are measured and recorded:
- **Objective Combination**: The weighted combination of objectives chosen
- **Objectives**: Each objective value
- **Solving Time**: The time the solver use to find the solution
- **Memory Usage**: The peak memory consumption during solving

The results are stored in a CSV file with the following columns:
- `obj`: Objective combination number
- `code`: Lambda and window of generated instances used
- `instance`: Instance number
- `time_to_optimum`: The time the solver use to find the solution
- `objective`: The value of the weighted combination of objectives
- `f1`: First objective value
- `f2`: Secondobjective value
- `f3`: Third objective value
- `f4`: Fourth objective value
- `f5`: Fifth objective value
- `f6`: Sixth objective value
- `memory_used`: The peak memory consumption during solving
- `seed`: The seed used for the experiment

and other columns that are not insteresting for this particular project.


## Project Structure

```
RTSP_optimization/
├── AblationBoxPlot/            # Box plot for ablation optimality gap study
├── Averages/                   # Averages of the results
├── BatchSimulatedAnnealing/    # Daily Simulated Annealing implementation
├── box_plots/                  # Box plots
├── cd-diagram-master/          # Critical Difference diagrams code
├── data/                       # Problem Instances
├── Parallel_plots/             # Parallel plots for all metrics averaged across obj combination, lamba and windows
├── Scatter_plots/              # Scatter plots of average across obj combination, lamba and windows
├── Scatter_plots_obj/          # Scatter plots of average across obj combination
├── SimulatedAnnealing/         # Plain and Reheat Simulated Annealing implementation
├── solutions/                  # All experiments outputs and the CSV with the experiments results
├── Appointment.py              # Entity not used for this project
├── Site.py                     # Entity not used for this project
├── Machine.py                  # Entity used for object oriented formulation
├── Patient.py                  # Entity used for object oriented formulation
├── TimeWindow.py               # Entity used for object oriented formulation
├── TreatmentProtocol.py        # Entity used for object oriented formulation
├── Day.py                      # Entity used for object oriented formulation
├── DataInit.py                 # Helper data structure to contain all the entities
├── batch_CG_CPLEX.py           # Code for scheduling daily batch using Column Generation with CPLEX Python API
├── batch_IP_solver_CPLEX.py    # Code for scheduling daily batch using IP with CPLEX Python API
├── batch_IP_solver.py          # Code for scheduling daily batch using IP with OR-Tools framework
├── CG_solver_CPLEX.py          # Code for scheduling offline using Column Generation with CPLEX Python API
├── CG_solver.py                # Code for scheduling offline using Column Generation with OR-Tools framework
├── IP_solver_CPLEX.py          # Code for scheduling offline using IP with CPLEX Python API
├── IP_solver_MIP.py            # Code for scheduling offline using IP with MIP framework
├── IP_solver.py                # Code for scheduling offline using IP with OR-Tools framework
├── Heuristic_daily_SA.py       # Code for scheduling using Daily SA methodology
├── Heuristic.py                # Code for scheduling online with First Fit and Best Fit heuristics
├── readData.py                 # Script for reading real world data and create entities
├── readDataGenerated.py        # Script for reading generated data and create entities (used for the project)
├── box_plots.py                # Box plots generator
├── parallelPlot.py             # Script for generating parallel plots
├── saveAverageResults.py       # Script for saving averages of results
├── scatter_plot_obj.py         # Script for plotting averages across obj combination
├── scatter_plot.py             # Script for plotting averages across obj combination, lamba and windows
├── main.py                     # Main script to run the experiments
├── .gitignore          
├── environment_CPLEX.yaml 
├── environment.yaml
└── README.md           
```

## Contacts
- Chiara C. Rambaldi Migliore - cc.rambaldimigliore@unitn.it
- Marco Roveri - marco.roveri@unitn.it
- Giovanni Iacca - giovanni.iacca@unitn.it
