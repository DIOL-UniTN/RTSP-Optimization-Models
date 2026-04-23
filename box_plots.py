import pandas as pd
import os
import matplotlib.pyplot as plt
import seaborn as sns
import scienceplots

# --- Load and preprocess ---
def load_and_clean(filepath):
    df = pd.read_csv(filepath)
    placeholder_values = {
        "objective": 1e9, 
        "time to optimum": 5000, 
        "memory used": 250,
        "f1":300, 
        "f2":0, 
        "f3":100, 
        "f4":5000, 
        "f5":1600, 
        "f6":3000
    }
    for col in ["objective", "time to optimum", "memory used", "f1", "f2", "f3", "f4", "f5", "f6"]:
        df[col] = pd.to_numeric(df[col], errors='coerce')  # Turn '---' into NaN
        if col == "time to optimum" and filepath in ['solutions/ortools_CPLEX.csv', 'solutions/heuristic_BF.csv', 'solutions/heuristic_FF.csv']:
            df['time to optimum'] = df['time to optimum']/1000
        df[col] = df[col].fillna(placeholder_values[col])  # Fill missing with very large penalty
    
    return df

alg1_df = load_and_clean('solutions/batch_ortools_SAT.csv')
alg2_df = load_and_clean('solutions/batch_python_CPLEX.csv')
alg3_df = load_and_clean('solutions/heuristic_FF.csv')
alg4_df = load_and_clean('solutions/heuristic_BF.csv')
alg5_df = load_and_clean('solutions/ortools_CG.csv')
alg6_df = load_and_clean('solutions/ortools_CPLEX.csv')
alg7_df = load_and_clean('solutions/python_CPLEX_CG.csv')
alg8_df = load_and_clean('solutions/python_CPLEX.csv')

# --- Setup your 8 DataFrames ---
algorithm_dfs = {
    'ILP SAT': alg1_df,
    'ILP CPLEX': alg2_df,
    'First Fit': alg3_df,
    'Best Fit': alg4_df,
}

# Define metrics
metrics = ["objective", "time to optimum", "memory used", "f1", "f2", "f3", "f4", "f5", "f6"]
y_limits = [(5000, 40000), (0.02, 3000), (0.08, 200), (1, 1000), (1, 10), (1, 5000), (1, 10000), (1, 2000), (1, 5000)]

# Create output folder
output_folder = "box_plots"
os.makedirs(output_folder, exist_ok=True)

y_labels = {
    'time to optimum': 'Solving Time', 
    'objective': 'Equation (1) Value', 
    'memory used': 'Memory Usage', 
    'f1': 'Objective $f_1$', 
    'f2': 'Objective $f_2$', 
    'f3': 'Objective $f_3$', 
    'f4': 'Objective $f_4$', 
    'f5': 'Objective $f_5$', 
    'f6': 'Objective $f_6$'
}

# Main loop
for ind_metric, metric in enumerate(metrics):
    print(f"\n\n=== Analyzing metric: {metric.upper()} ===")
    
    # Extract the values
    data_per_algorithm = []
    for algo_name, df in algorithm_dfs.items():
        if algo_name not in ['Best Fit', 'First Fit']:
            group_size = 80  # Each objective has 80 instances
            num_groups = 4
            for i in range(1, num_groups + 1):
                # Create a new DataFrame for each objective group (1 to 4)
                start_idx = (i - 1) * group_size
                end_idx = i * group_size
                df_group = df.iloc[start_idx:end_idx, :]
                data_per_algorithm.append(df_group[metric].values)
        else:
            data_per_algorithm.append(df[metric].values)
    
    algo_names = [
        'ILP SAT Comb. 1', 'ILP SAT Comb. 2', 'ILP SAT Comb. 3', 'ILP SAT Comb. 4',
        'ILP CPLEX Comb. 1', 'ILP CPLEX Comb. 2', 'ILP CPLEX Comb. 3', 'ILP CPLEX Comb. 4',
        'First Fit', 'Best Fit'
    ]
    
    # --- Boxplot for Performance Distribution ---
    # Prepare the data for the boxplot
    df = pd.DataFrame(data_per_algorithm).transpose()
    df.columns = algo_names
    
    # Plot Boxplot
    plt.style.use(['science', 'nature', 'muted'])
    #plt.figure(figsize=(18, 6))
    f, ax = plt.subplots(figsize=(18, 6))

    ax.set_yscale("log")
    ax.set_xlabel('Algorithm', fontsize=20)
    ax.set_ylabel(y_labels[metric], fontsize=20)
    ax.tick_params(axis='both', which='major', labelsize=16)

    ax.set_yscale("log")
    plt.ylim(y_limits[ind_metric])
    
    sns.boxplot(data=df, showfliers=False)
    
    # Save the boxplot
    plt.tight_layout()
    plt.savefig(os.path.join(output_folder, f"boxplot_{metric}.pdf"))
    plt.close()
    
    print(f"Boxplot saved to {output_folder}/boxplot_{metric}.pdf")


    # if metric in ["objective", "f1", "f2", "f3", "f4", "f5", "f6"]:
    #     # --- Boxplot for Performance Distribution by Objective (4 separate plots) ---
    #     # Split the data into 4 groups for the 'objective' metric
    #     group_size = 80  # Each objective has 80 instances
    #     num_groups = 4

    #     # Prepare the data for each objective
    #     for i in range(1, num_groups + 1):
    #         # Create a new DataFrame for each objective group (1 to 4)
    #         start_idx = (i - 1) * group_size
    #         end_idx = i * group_size
    #         df_group = df.iloc[start_idx:end_idx, :]
            
    #         # Plot Boxplot
    #         plt.figure(figsize=(12, 6))
    #         sns.boxplot(data=df_group, palette="Set2", showfliers=False)
            
    #         # Add title, labels, and axis labels
    #         plt.title(f'Objective Value Distribution (Makespan) for Algorithms - {metric}', fontsize=14)
    #         plt.xlabel('Algorithm', fontsize=12)
    #         plt.ylabel(f'{metric} Value', fontsize=12)
            
    #         # Save the boxplot for the current objective
    #         plt.tight_layout()
    #         plt.savefig(os.path.join(output_folder, f"boxplot_objective_{i}_{metric}.png"))
    #         plt.close()

    #         print(f"Boxplot for Objective {i} saved to {output_folder}/boxplot_objective_{i}_{metric}.png")