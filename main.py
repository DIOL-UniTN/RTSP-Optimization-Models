import pickle
import os
import argparse
import random
import numpy as np
import resource
import csv

parser = argparse.ArgumentParser(description='Solve different instances of RTSP')

parser.add_argument('-g', dest='gen', action='store',
                    help='data generation code', type=str, default='16_2')
parser.add_argument('-i', dest='instance', action='store',
                    help='instance number', type=int, default=0)

parser.add_argument('-p', dest='period', action='store',
                    help='weekly/monthly', type=str, default='monthly')
parser.add_argument('-d', dest='dataset_folder', action='store',
                    help='dataset folder', type=str, default='frimodig_instances')

parser.add_argument('--all', dest='all_instances', action=argparse.BooleanOptionalAction,
                    help='run all instances at once', type=bool, default=False)
parser.add_argument('-o', dest='obj', action='store',
                    help='Objective number', type=int, default=1)
parser.add_argument('-t', dest='time_limit', action='store',
                    help='time limit', type=int, default=3600000)
parser.add_argument('-s', dest='seed', action='store',
                    help='Seed', type=int, default=198743)
parser.add_argument('-f', dest='func', action='store', 
                    help='Function to launch', type=str, default='ortools_CPLEX')
parser.add_argument('-filename', dest='instance_file', action='store',
                    help='instance filename', type=str, default='')

parser.add_argument('-he', dest='heuristic', action='store',
                        help='Start heuristic for SA', type=str, default="FirstFit")

parser.add_argument('-temp', dest='temperature', action='store',
                    help='start temperature SA', type=int, default=50)
parser.add_argument('-a', dest='alpha', action='store',
                    help='alpha SA', type=float, default=0.99)
parser.add_argument('-k', dest='kMax', action='store',
                    help='kMax SA', type=int, default=150000)

parser.add_argument('-tdm', dest='twDays', action='store',
                    help='twDays SA', type=int, default=1)
parser.add_argument('-tsm', dest='twShift', action='store',
                    help='twShift SA', type=int, default=1)
parser.add_argument('-mdm', dest='machineDays', action='store',
                    help='machineDays SA', type=int, default=1)
parser.add_argument('-msm', dest='machineShift', action='store',
                    help='machineShift SA', type=int, default=1)

parser.add_argument('-sht', dest='shiftTwProb', action='store',
                    help='shiftTwProb SA', type=float, default=1/5)
parser.add_argument('-shm', dest='shiftMachineProb', action='store',
                    help='shiftMachineProb SA', type=float, default=1/5)
parser.add_argument('-swt', dest='swapTwProb', action='store',
                    help='swapTwProb SA', type=float, default=1/5)
parser.add_argument('-swm', dest='swapMachineProb', action='store',
                    help='swapMachineProb SA', type=float, default=1/5)
parser.add_argument('-shd', dest='shiftDaysProb', action='store',
                    help='shiftDaysProb SA', type=float, default=1/5)

args = parser.parse_args()

alphas = {
    1: {
        'alpha_1': 50,
        'alpha_2': 100,
        'alpha_3': 1,
        'alpha_4': 0,
        'alpha_5': 10,
        'alpha_6': 10
    },
    2: {
        'alpha_1': 50,
        'alpha_2': 100,
        'alpha_3': 1,
        'alpha_4': 1,
        'alpha_5': 0,
        'alpha_6': 0
    },
    3: {
        'alpha_1': 100,
        'alpha_2': 0,
        'alpha_3': 1,
        'alpha_4': 0,
        'alpha_5': 10,
        'alpha_6': 0
    },
    4: {
        'alpha_1': 100,
        'alpha_2': 0,
        'alpha_3': 1,
        'alpha_4': 5,
        'alpha_5': 10,
        'alpha_6': 10
    }
}


def runFunc(func, args, alphas):
    result = trace_peak_memory(func, args, alphas)
    save_csv(result['csv'], f'solutions/{args.func}.csv')
    savePickle(result['pickle'], f'solutions/{args.func}.pickle', args)

def get_peak_memory():
    """Returns peak memory usage in MB."""
    peak_self = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_children = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    peak_total = peak_self + peak_children
    # return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024
    return peak_total / 1024 / 1024

def trace_peak_memory(func, *args, **kwargs):
    """Runs a function and returns its peak memory usage."""
    mem_before = get_peak_memory()

    # seed = 152948
    # instance = '../instances/ClassicBenchmark/jobshop_swv02'
    # IP_solver.solve(instance, seed)
    result = func(*args, **kwargs)

    mem_after = get_peak_memory()
    
    peak_usage = max(mem_before, mem_after)  # Peak memory at any point
    #print(f"Peak Memory Usage: {peak_usage:.2f} MB")

    result['csv']['memory used'] = peak_usage

    return result  # Return function output if needed

def save_csv(obj_to_append, csv_filename = 'output.csv'):
    # Leggere l'ordine delle colonne dal file
    with open(csv_filename, 'r', newline='') as csvfile:
        reader = csv.reader(csvfile)
        fieldnames = next(reader)  # Prima riga con i nomi delle colonne

    # Open in append mode ('a')
    obj_to_append['fileName'] = args.instance_file
    
    with open(csv_filename, 'a', newline='') as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)

        writer.writerow(obj_to_append)  # Append new rows without writing the header

    print(f"New rows appended successfully to {csv_filename}!")


def savePickle(res, fileName, args):
    if not os.path.exists(fileName):
        open(fileName, 'x')

    with open(fileName, 'rb') as handle:
        try:
            results = pickle.load(handle)
        except EOFError:
            results = {}

    results[(args.instance_file, args.seed)] = res
    #print(results)

    with open(fileName, 'wb') as handle:
        pickle.dump(results, handle, protocol=pickle.HIGHEST_PROTOCOL)   


if __name__ == '__main__':
    random.seed(args.seed)
    np.random.seed(args.seed)

    if args.func == 'ortools_CPLEX':
        import IP_solver
        func = IP_solver.solve
    elif args.func == 'python_CPLEX':
        import IP_solver_CPLEX
        func = IP_solver_CPLEX.solve
    elif args.func == 'python_CPLEX_newDS':
        import IP_solver_CPLEX_newDS
        func = IP_solver_CPLEX_newDS.solve
    elif args.func == 'MIP_GRB':
        import IP_solver_MIP
        func = IP_solver_MIP.solve
    elif args.func == 'ortools_CG':
        import CG_solver
        func = CG_solver.solve
    elif args.func == 'python_CPLEX_CG':
        import CG_solver_CPLEX
        func = CG_solver_CPLEX.solve
    elif args.func == 'batch_ortools_SAT':
        import batch_IP_solver
        func = batch_IP_solver.solveSAT
    elif args.func == 'batch_ortools_CPLEX':
        import batch_IP_solver
        func = batch_IP_solver.solveCPLEX
    elif args.func == 'batch_python_CPLEX':
        import batch_IP_solver_CPLEX
        func = batch_IP_solver_CPLEX.solve
    elif args.func == 'batch_python_CPLEX_newDS':
        import batch_IP_solver_CPLEX_newDS
        func = batch_IP_solver_CPLEX_newDS.solve
    elif args.func == 'batch_CG_CPLEX':
        import batch_CG_CPLEX
        func = batch_CG_CPLEX.solve
    elif args.func == 'heuristic_FF':
        import Heuristic_new_dataStructure
        func = Heuristic_new_dataStructure.heuristic
    elif args.func == 'heuristic_BF':
        import Heuristic_new_dataStructure
        func = Heuristic_new_dataStructure.heuristic
    elif args.func in ['simulatedAnnealing','simulatedAnnealingAblation', 'simulatedAnnealingWeekly', 'simulatedAnnealingReal']:
        import SimulatedAnnealing.main as SA
        func = SA.benchmarkSA
    elif args.func == 'simulatedAnnealingDaily':
        import Heuristic_daily_SA as dailySA
        func = dailySA.benchmark_daily_SA
    elif args.func == 'simulatedAnnealingReheat':
        import SimulatedAnnealing.main_reheating as SA_reheat
        func = SA_reheat.benchmarkSA
    elif args.func == 'statistics_SA':
        import SimulatedAnnealing.statistics_SA as stat_SA
        func = stat_SA.statisticsSA
    else:
        print('Wrong function to launch, exiting')
        exit()

    if (args.all_instances):
        for inst in range(20):
            setattr(args, 'instance', inst)
            setattr(args, "instance_file", f'pickle_data/{args.period}/{args.dataset_folder}/{args.gen}/{args.instance}.pk')
            runFunc(func, args, alphas)
    else:
        if args.instance_file == '':
            setattr(args, "instance_file", f'pickle_data/{args.period}/{args.dataset_folder}/{args.gen}/{args.instance}.pk')
        
        runFunc(func, args, alphas)