import pandas as pd
import matplotlib.pyplot as plt
import scienceplots
import os

# Carica i tre file
df1 = pd.read_csv('Averages/obj_code_batch_python_CPLEX.csv')
df2 = pd.read_csv('Averages/obj_code_batch_ortools_SAT.csv')
df3 = pd.read_csv('Averages/obj_code_heuristic_FF.csv')
df4 = pd.read_csv('Averages/obj_code_heuristic_BF.csv')

# Aggiungi colonna con etichetta x = obj + "_" + code
df1['label'] = df1['obj'].astype(str) + "_" + df1['code']
df2['label'] = df2['obj'].astype(str) + "_" + df2['code']
df3['label'] = df3['obj'].astype(str) + "_" + df3['code']
df4['label'] = df4['obj'].astype(str) + "_" + df4['code']

# Create output folder
output_folder = "Scatter_plots"
os.makedirs(output_folder, exist_ok=True)

# Ordina le label in modo coerente
all_labels = sorted(set(df1['label']) | set(df2['label']) | set(df3['label']) | set(df4['label']))

# Crea dizionario per mappare label a posizione numerica sull’asse x
label_to_x = {label: i for i, label in enumerate(all_labels)}

y_labels = {
    'time to optimum': 'Solving Time', 
    'objective': 'Obj Sum - Equation (1)', 
    'memory used': 'Memory Usage', 
    'f1': 'Objective $f_1$', 
    'f2': 'Objective $f_2$', 
    'f3': 'Objective $f_3$', 
    'f4': 'Objective $f_4$', 
    'f5': 'Objective $f_5$', 
    'f6': 'Objective $f_6$'
}

log_scale = {
    'time to optimum': True, 
    'objective': True, 
    'memory used': True, 
    'f1': False, 
    'f2': False, 
    'f3': False, 
    'f4': False, 
    'f5': False, 
    'f6': False
}

for metric in ['time to optimum', 'objective', 'memory used', 'f1', 'f2', 'f3', 'f4', 'f5', 'f6']:
    # Crea figura
    plt.style.use(['science', 'nature', 'muted'])
    fig, ax = plt.subplots(figsize=(15, 5.25))

    # Plotta i punti
    plt.scatter([label_to_x[l] for l in df1['label']], df1[metric], label='CPLEX', s=130, marker='s')
    plt.scatter([label_to_x[l] for l in df2['label']], df2[metric], label='CP-SAT', s=120, marker='o')
    plt.scatter([label_to_x[l] for l in df3['label']], df3[metric], label='First Fit', s=110, marker='^')
    plt.scatter([label_to_x[l] for l in df4['label']], df4[metric], label='Best Fit', s=100, marker='v')

    # Etichette asse x
    plt.xticks(ticks=range(len(all_labels)), labels=all_labels, rotation=45)
    plt.yticks()

    plt.legend(fontsize=16, loc='upper center', bbox_to_anchor=(0.5, 1.3), ncol=4, markerscale=1)
    if log_scale[metric]:
        ax.set_yscale("log")
    ax.set_xlabel('Obj Combination \# + Instance', fontsize=16)
    ax.set_ylabel(y_labels[metric], fontsize=16)
    ax.tick_params(axis='both', which='major', labelsize=14)

    plt.tight_layout(rect=[0, 0.05, 1, 0.85])  # Adjust to make room for the legend and title
    plt.grid(True, linewidth=0.2)
    plt.savefig(os.path.join(output_folder, f"{metric}.pdf"), bbox_inches='tight')
    plt.close()
