import pandas as pd
import matplotlib.pyplot as plt
import scienceplots
import os
import numpy as np
from matplotlib.lines import Line2D
from scipy.interpolate import make_interp_spline


def getDataframe(obj = None):
    # Carica i tre file
    df0 = pd.read_csv('Averages/obj_python_CPLEX.csv')
    df1 = pd.read_csv('Averages/obj_batch_python_CPLEX_t_3600.csv')
    df2 = pd.read_csv('Averages/obj_batch_python_CPLEX.csv')
    df3 = pd.read_csv('Averages/obj_batch_ortools_SAT_t_3600.csv')
    df4 = pd.read_csv('Averages/obj_heuristic_FF.csv')
    df5 = pd.read_csv('Averages/obj_heuristic_BF.csv')
    df6 = pd.read_csv('Averages/obj_simulatedAnnealing_FF.csv')
    df7 = pd.read_csv('Averages/obj_simulatedAnnealing_BF.csv')

    df0['method'] = 'CPLEX'
    df1['method'] = 'CPLEX 1h'
    df2['method'] = 'CPLEX 200s'
    df3['method'] = 'CP-SAT 1h'
    df4['method'] = 'FF'
    df5['method'] = 'BF'
    df6['method'] = 'SA_FF'
    df7['method'] = 'SA_BF'

    df0['instance'] = df0['obj'].astype(str)
    df1['instance'] = df1['obj'].astype(str)
    df2['instance'] = df2['obj'].astype(str)
    df3['instance'] = df3['obj'].astype(str)
    df4['instance'] = df4['obj'].astype(str)
    df5['instance'] = df5['obj'].astype(str)
    df6['instance'] = df6['obj'].astype(str)
    df7['instance'] = df7['obj'].astype(str)

    df = pd.DataFrame()

    for metric in ['method', 'obj', 'time to optimum', 'objective', 'memory used']:
        if obj is not None:
            test = pd.concat([df1[df1['obj'] == obj][metric], df2[df2['obj'] == obj][metric], df3[df3['obj'] == obj][metric], df4[df4['obj'] == obj][metric], df5[df5['obj'] == obj][metric], df6[df6['obj'] == obj][metric]], ignore_index=True)
        else:
            test = pd.concat([df1[metric], df2[metric], df3[metric], df4[metric], df5[metric], df6[metric]], ignore_index=True)
        df = pd.concat([df, test], axis=1)

    return df

def parallel_plot(df, cols, colors, linestyle, labels, y_scales, output_folder, output_name, interpolation=True):
    from matplotlib import ticker

    plt.style.use(['science', 'nature', 'muted'])
    
    x = [i for i in range(len(cols))]

    fig, axes = plt.subplots(1, len(x)-1, sharey=False, figsize=(15,3.75))
    fig.subplots_adjust(right=0.82)

    # Get min, max and range for each column
    # Normalize the data for each column
    min_max_range = {}
    for col in cols:
        if y_scales[col] == 'log':
            df[col] = df[col].replace(0, np.nan)  # Avoid log(0)
            df[col] = np.log10(df[col])           # Apply log transform
            df[col] = df[col].fillna(df[col].min())  # Handle -inf from log(0)
        
        min_max_range[col] = [df[col].min(), df[col].max(), np.ptp(df[col])]
        df[col] = np.true_divide(df[col] - df[col].min(), np.ptp(df[col]))

    # Plot each row
    for i, ax in enumerate(axes):
        for idx in df.index:
            mpg_category = df.loc[idx, 'method']
            if interpolation:
                y = df.loc[idx, cols].values
                x_dense = np.linspace(x[0], x[-1], 100)  # More points for smoothness

                # Only interpolate if there are at least 3 points (spline needs degree + 1)
                if len(x) >= 3:
                    spline = make_interp_spline(x, y, k=2)  # k=2 for quadratic, k=3 for cubic
                    y_smooth = spline(x_dense)
                    x_to_plot = x_dense
                    y_to_plot = y_smooth
                    # ax.plot(x_dense, y_smooth, color=colors[mpg_category], linestyle=linestyle[df.loc[idx, 'obj']], s)
                else:
                    x_to_plot = x
                    y_to_plot = y
                    # ax.plot(x, y, color=colors[mpg_category], linestyle=linestyle[df.loc[idx, 'obj']])
            else: 
                x_to_plot = x
                y_to_plot = df.loc[idx, cols]
                # ax.plot(x, df.loc[idx, cols], colors[mpg_category], linestyle=linestyle[df.loc[idx, 'obj']])

            ax.plot(x_to_plot, y_to_plot, colors[mpg_category], linestyle=linestyle[df.loc[idx, 'obj']], linewidth=1.7)

        ax.set_xlim([x[i], x[i+1]])
        
    # Set the tick positions and labels on y axis for each plot
    # Tick positions based on normalised data
    # Tick labels are based on original data
    
    # def set_ticks_for_axis(dim, ax, ticks):
    #     min_val, max_val, val_range = min_max_range[cols[dim]]
    #     step = val_range / float(ticks-1)
    #     tick_labels = [round(min_val + step * i, 2) for i in range(ticks)]
    #     norm_min = df[cols[dim]].min()
    #     norm_range = np.ptp(df[cols[dim]])
    #     norm_step = norm_range / float(ticks-1)
    #     ticks = [round(norm_min + norm_step * i, 2) for i in range(ticks)]
    #     ax.yaxis.set_ticks(ticks)
    #     ax.set_yticklabels(tick_labels)

    def set_ticks_for_axis(dim, ax, ticks):
        col = cols[dim]
        min_val, max_val, val_range = min_max_range[col]
        step = val_range / float(ticks-1)
        tick_vals = [min_val + step * i for i in range(ticks)]
        
        if y_scales[col] == 'log':
            tick_labels = [round(10**val, 2) for val in tick_vals]  # Invert log
        else:
            tick_labels = [round(val, 2) for val in tick_vals]

        norm_vals = [(val - min_val) / val_range for val in tick_vals]
        ax.yaxis.set_ticks(norm_vals)
        ax.set_yticklabels(tick_labels, fontsize=12)


    for dim, ax in enumerate(axes):
        ax.xaxis.set_major_locator(ticker.FixedLocator([dim]))
        set_ticks_for_axis(dim, ax, ticks=6)
        ax.set_xticklabels([labels[cols[dim]]], fontsize=14)
        ax.tick_params(axis='x', pad=10)
        

    # Move the final axis' ticks to the right-hand side
    ax = plt.twinx(axes[-1])
    dim = len(axes)
    ax.xaxis.set_major_locator(ticker.FixedLocator([x[-2], x[-1]]))
    set_ticks_for_axis(dim, ax, ticks=6)
    ax.set_xticklabels([labels[cols[-2]], labels[cols[-1]]])


    # Remove space between subplots
    plt.subplots_adjust(wspace=0)

    # Add legend to plot
    # plt.legend(
    #     [plt.Line2D((0,1),(0,0), color=colors[cat]) for cat in list(set(df['method']))] + [plt.Line2D((0,1),(0,0), color='black', linestyle=linestyle[cat]) for cat in list(set(df['obj']))],
    #     list(set(df['method'])) + list(set(df['obj'])),
    #     bbox_to_anchor=(1.2, 1), loc=2, borderaxespad=0.)
    plt.legend(
        [plt.Line2D((0,1),(0,0), color=colors[cat]) for cat in ['CPLEX','CPLEX 1h','CP-SAT 1h','CPLEX 200s','FF','BF', 'SA_FF', 'SA_BF']] +
        [plt.Line2D((0,1),(0,0), color='black', linestyle=linestyle[cat]) for cat in sorted(set(df['obj']))],
        ['CPLEX','CPLEX 1h','CP-SAT 1h','CPLEX 200s','FF','BF', 'SA_FF', 'SA_BF'] + 
        [f"\# {cat}" for cat in sorted(set(df['obj']))],
        loc='upper center',
        bbox_to_anchor=(0, 1.15),
        ncol=8,
        frameon=False, fontsize=14
    )

    #plt.title("Comparing RTSP Metrics")
    plt.savefig(os.path.join(output_folder, f"{output_name}.pdf"), bbox_inches='tight')
    #plt.show()
    plt.clf()
    plt.cla()
    plt.close()

if __name__ == '__main__':
    # Create output folder
    output_folder = "Parallel_plots"
    os.makedirs(output_folder, exist_ok=True)

    labels = {
        'time to optimum': 'Solving Time', 
        'memory used': 'Memory Usage',
        'objective': 'Obj. Sum -- Eq. (1)'
    }

    cols = ['time to optimum', 'memory used', 'objective']
    
    colors = {
        'CPLEX': '#CC6677',
        'CPLEX 1h': '#332288',
        'CP-SAT 1h': '#DDCC77',
        'CPLEX 200s': '#117733',
        'FF': '#88CCEE',
        'BF': '#882255',
        'SA_FF': '#44AA99',
        'SA_BF': '#999933'
        #'AA4499', 'DDDDDD'
    }
    linestyle = {
        1: '-',
        2: '--',
        3: '-.',
        4: ':'
    }
    y_scales = {
        'time to optimum': 'linear',
        'objective': 'linear',
        'memory used': 'linear'
    }
    df1 = getDataframe(1)
    df2 = getDataframe(2)
    df3 = getDataframe(3)
    df4 = getDataframe(4)
    df = getDataframe()

    # # Complete linear
    parallel_plot(df, cols, colors, linestyle, labels, y_scales, output_folder, 'complete', False)
    # # Complete linear with interpolation
    # parallel_plot(df, cols, colors, linestyle, labels, y_scales, output_folder, 'complete_interpolation', True)
    # # Obj weights #1 linear
    parallel_plot(df1, cols, colors, linestyle, labels, y_scales, output_folder, 'obj_1', False)
    # # Obj weights #1 linear with interpolation
    # parallel_plot(df1, cols, colors, linestyle, labels, y_scales, output_folder, 'obj_1_interpolation', True)
    # # Obj weights #2 linear
    parallel_plot(df2, cols, colors, linestyle, labels, y_scales, output_folder, 'obj_2', False)
    # # Obj weights #2 linear with interpolation
    # parallel_plot(df2, cols, colors, linestyle, labels, y_scales, output_folder, 'obj_2_interpolation', True)
    # # Obj weights #3 linear
    parallel_plot(df3, cols, colors, linestyle, labels, y_scales, output_folder, 'obj_3', False)
    # # Obj weights #3 linear with interpolation
    # parallel_plot(df3, cols, colors, linestyle, labels, y_scales, output_folder, 'obj_3_interpolation', True)
    # # Obj weights #4 linear
    parallel_plot(df4, cols, colors, linestyle, labels, y_scales, output_folder, 'obj_4', False)
    # # Obj weights #4 linear with interpolation
    # parallel_plot(df4, cols, colors, linestyle, labels, y_scales, output_folder, 'obj_4_interpolation', True)

    y_scales = {
        'time to optimum': 'log',
        'objective': 'log',
        'memory used': 'log'
    }
    # # Complete logarithmic
    # parallel_plot(df, cols, colors, linestyle, labels, y_scales, output_folder, 'log_complete', False)
    # # Complete logarithmic with interpolation
    # parallel_plot(df, cols, colors, linestyle, labels, y_scales, output_folder, 'log_complete_interpolation', True)
    # # Obj weights #1 logarithmic
    # parallel_plot(df1, cols, colors, linestyle, labels, y_scales, output_folder, 'log_obj_1', False)
    # # Obj weights #1 logarithmic with interpolation
    # parallel_plot(df1, cols, colors, linestyle, labels, y_scales, output_folder, 'log_obj_1_interpolation', True)
    # # Obj weights #2 logarithmic
    # parallel_plot(df2, cols, colors, linestyle, labels, y_scales, output_folder, 'log_obj_2', False)
    # # Obj weights #2 logarithmic with interpolation
    # parallel_plot(df2, cols, colors, linestyle, labels, y_scales, output_folder, 'log_obj_2_interpolation', True)
    # # Obj weights #3 logarithmic
    # parallel_plot(df3, cols, colors, linestyle, labels, y_scales, output_folder, 'log_obj_3', False)
    # # Obj weights #3 logarithmic with interpolation
    # parallel_plot(df3, cols, colors, linestyle, labels, y_scales, output_folder, 'log_obj_3_interpolation', True)
    # # Obj weights #4 logarithmic
    # parallel_plot(df4, cols, colors, linestyle, labels, y_scales, output_folder, 'log_obj_4', False)
    # # Obj weights #4 logarithmic with interpolation
    # parallel_plot(df4, cols, colors, linestyle, labels, y_scales, output_folder, 'log_obj_4_interpolation', True)