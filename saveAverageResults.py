import pandas as pd
import os

files = ['python_CPLEX', 'batch_ortools_SAT_t_3600', 'batch_python_CPLEX', 'batch_python_CPLEX_t_3600', 'heuristic_FF', 'heuristic_BF']
# files = ['simulatedAnnealingDaily_FF', 'simulatedAnnealingDaily_BF', 'simulatedAnnealingReheat_FF', 'simulatedAnnealingReheat_BF',
#          'simulatedAnnealingAblation_bf_0', 'simulatedAnnealingAblation_bf_1', 'simulatedAnnealingAblation_bf_2', 'simulatedAnnealingAblation_bf_3', 'simulatedAnnealingAblation_bf_4',
#          'simulatedAnnealingAblation_ff_0', 'simulatedAnnealingAblation_ff_1', 'simulatedAnnealingAblation_ff_2', 'simulatedAnnealingAblation_ff_3', 'simulatedAnnealingAblation_ff_4']

groupBy = [['obj', 'code'], ['obj', 'seed'], ['obj'], ['obj', 'code', 'instance'], ['obj', 'code', 'startHeuristic', 'seed']]

prefix = ['obj_code', 'obj_seed', 'obj', 'obj_code_instance', 'obj_code_he_seed']

# av_index = 0 #select if you want to average across obj combination and code
# av_index = 1 #select if you want to average across the obj combination and seed
av_index = 2 #select if you want to average only across the obj combination
# av_index = 3
# av_index = 4

# Create output folder
output_folder = "Averages"
os.makedirs(output_folder, exist_ok=True)

for file in files:
    # Carica il CSV
    df = pd.read_csv(f'solutions/{file}.csv')

    # Sostituisci '---' con 3600000 nella colonna "time to optimum"
    if file != 'batch_python_CPLEX':
        df['time to optimum'] = df['time to optimum'].replace('---', 3600).astype(float)
        #df['objective'] = df['objective'].replace('---', 50000).astype(float)
    else:
        df['time to optimum'] = df['time to optimum'].replace('---', 200).astype(float)
        #df['objective'] = df['objective'].replace('---', 500000).astype(float)
         
    df['objective'] = df['objective'].replace('---', float(df['objective'].max())).astype(float)
    df['memory used'] = df['memory used'].replace('---', 100).astype(float)
    df['f1'] = df['f1'].replace('---', 300).astype(float)
    df['f2'] = df['f2'].replace('---', 0).astype(float)
    df['f3'] = df['f3'].replace('---', 100).astype(float)
    df['f4'] = df['f4'].replace('---', 5000).astype(float)
    df['f5'] = df['f5'].replace('---', 1600).astype(float)
    df['f6'] = df['f6'].replace('---', 3000).astype(float)

    # 'ortools_CPLEX', 'heuristic_BF', 'heuristic_FF' have the time expressed in milliseconds, here it is converted in seconds
    if file in ['heuristic_BF', 'heuristic_FF']:
            df['time to optimum'] = df['time to optimum']/1000

    df_mean = df.groupby(groupBy[av_index], dropna=False)[['time to optimum', 'objective', 'memory used', 'f1', 'f2', 'f3', 'f4', 'f5', 'f6']].mean().reset_index() #, 'move_0_accepted','move_1_accepted','move_2_accepted','move_3_accepted','move_4_accepted','move_0_increasings','move_1_increasings','move_2_increasings','move_3_increasings','move_4_increasings','move_0_gains','move_1_gains','move_2_gains','move_3_gains','move_4_gains','move_0_count','move_1_count','move_2_count','move_3_count','move_4_count'
    df_std = df.groupby(groupBy[av_index], dropna=False)[['time to optimum', 'objective', 'memory used', 'f1', 'f2', 'f3', 'f4', 'f5', 'f6']].std().reset_index() #, 'move_0_accepted','move_1_accepted','move_2_accepted','move_3_accepted','move_4_accepted','move_0_increasings','move_1_increasings','move_2_increasings','move_3_increasings','move_4_increasings','move_0_gains','move_1_gains','move_2_gains','move_3_gains','move_4_gains','move_0_count','move_1_count','move_2_count','move_3_count','move_4_count'

    df_mean.to_csv(f'Averages/{prefix[av_index]}_{file}.csv', index=False)
    df_std.to_csv(f'Std/{prefix[av_index]}_{file}.csv', index=False)
