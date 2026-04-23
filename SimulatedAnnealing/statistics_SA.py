import time
from SimulatedAnnealing.SimulatedAnnealing import SimulatedAnnealing
import os
import argparse

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Solve different instances of RTSP')
    #-i $INSTANCE --seed ${SEED} ${CONFIG_PARAMS}
    parser.add_argument('-i', dest='instance', action='store',
                        help='instance number', type=str, default='data/16_2/16_2_0.pickle')
    parser.add_argument('--seed', dest='seed', action='store',
                        help='Seed', type=int, default=42)
    parser.add_argument('-o', dest='objective', action='store',
                        help='Objective number', type=int, default=1)
    parser.add_argument('-he', dest='heuristic', action='store',
                        help='Heuristic', type=str, default="FirstFit")

    parser.add_argument('-temp', dest='temperature', action='store',
                        help='start temperature', type=int, default=50)
    parser.add_argument('-a', dest='alpha', action='store',
                        help='alpha', type=float, default=0.99)

    parser.add_argument('-tdm', dest='twDays', action='store',
                        help='twDays', type=int, default=1)
    parser.add_argument('-tsm', dest='twShift', action='store',
                        help='twShift', type=int, default=1)
    parser.add_argument('-mdm', dest='machineDays', action='store',
                        help='machineDays', type=int, default=1)
    parser.add_argument('-msm', dest='machineShift', action='store',
                        help='machineShift', type=int, default=1)

    parser.add_argument('-sht', dest='shiftTwProb', action='store',
                        help='shiftTwProb', type=float, default=1/5)
    parser.add_argument('-shm', dest='shiftMachineProb', action='store',
                        help='shiftMachineProb', type=float, default=1/5)
    parser.add_argument('-swt', dest='swapTwProb', action='store',
                        help='swapTwProb', type=float, default=1/5)
    parser.add_argument('-swm', dest='swapMachineProb', action='store',
                        help='swapMachineProb', type=float, default=1/5)
    parser.add_argument('-shd', dest='shiftDaysProb', action='store',
                        help='shiftDaysProb', type=float, default=1/5)

    args = parser.parse_args()

    objWeightsCombinations = [
        [50, 100, 1, 0, 10, 10],
        [50, 100, 1, 1, 0, 0],
        [100, 0, 1, 0, 10, 0],
        [100, 0, 1, 5, 10, 10]
    ]

    # Input
    inputFile = args.instance
    #solutionFile = f'./solutions/{args.heuristic}/{args.instance}_obj_{args.obj}.pickle'

    instanceCode = os.path.splitext(os.path.basename(args.instance))[0]
    solutionFile = f'./solutions/{args.heuristic}/{instanceCode}_obj_{args.objective}.pickle'
    objWeights = objWeightsCombinations[args.objective-1]
    # Parameters
    neighbourProb = [
        args.shiftTwProb,
        args.shiftMachineProb,
        args.swapTwProb,
        args.swapMachineProb,
        args.shiftDaysProb,
    ]
    normFactor = sum(neighbourProb)
    neighbourProb = [el/normFactor for el in neighbourProb]

    startTemperature = args.temperature
    kMax = 150000
    alpha = args.alpha
    neighbourSizes = {
        'twDays': args.twDays, 
        'twShift': args.twShift, 
        'machineDays': args.machineDays, 
        'machineShift': args.machineShift
    }
    seed = args.seed

    sa = SimulatedAnnealing(inputFile, solutionFile, objWeights, neighbourSizes)
    print(sa.fitness.objective)
    best, bestval, historyAccepted, historyBest = sa.main(startTemperature, kMax, alpha, neighbourProb, seed)
    print("Legal", best.checkIfLegal(sa.input))
    f_obj = [row.sum() for row in bestval.objectiveMatrix.transpose()]
    print(f'f1: {f_obj[0]}, f2: {f_obj[1]}, f3: {f_obj[2]}, f4: {f_obj[3]}, f5: {f_obj[4]}, f6: {f_obj[5]}')
    print(bestval.objective)

# main.py -i "16_2_0" --seed 42 -o 1 -he "FirstFit" --temp 50 -a 0.99 -tdm 1 -tsm 1 -mdm 1 -msm 1 -sht 0.2 -shm 0.2 -swt 0.2 -swm 0.2 -shd 0.2

def statisticsSA(arguments, alphas, iterations=10000):
    inputFile = f'pickle_data/{arguments.period}/{arguments.dataset_folder}/{arguments.gen}/{arguments.instance}.pk'
    solutionFile = f'SimulatedAnnealing/solutions/{arguments.heuristic}/{arguments.period}/{arguments.dataset_folder}/{arguments.gen}/{arguments.instance}.pk'
    objWeights = [w for w in alphas[arguments.obj].values()]
    neighbourSizes = {
        'twDays': arguments.twDays, 
        'twShift': arguments.twShift, 
        'machineDays': arguments.machineDays, 
        'machineShift': arguments.machineShift
    }

    neighbourProb = [1/5 for el in range(5)]
    
    csvDict = {
        'obj': arguments.obj,
        'code': arguments.gen,
        'instance': arguments.instance,
        'seed': arguments.seed,
        'startHeuristic': arguments.heuristic
    }
    
    start_time = time.time()

    sa = SimulatedAnnealing(inputFile, solutionFile, objWeights, neighbourSizes)
    import numpy as np
    np.random.seed(arguments.seed)
    for i in range(iterations):
        former_obj = sa.fitness.objective # TODO check se objective viene passato per valore o per riferimento
        perturbation_index, residual_cap_moves, patient_appoint_moves, start_day_moves, old_obj_values = sa.neighbour(neighbourProb)
        sa.movesCount[perturbation_index] += 1
        if sa.fitness.objective <= former_obj:
            sa.acceptedMovesCounter[perturbation_index] += 1
            if  sa.fitness.objective < former_obj:
                if perturbation_index == 4:
                    print(former_obj, sa.fitness.objective)
                sa.improvingMovesCounter[perturbation_index] += 1
                sa.acceptedMovesGain[perturbation_index] += former_obj - sa.fitness.objective
        
        sa.undoMoves(residual_cap_moves, patient_appoint_moves, start_day_moves, old_obj_values)
        #best, bestval, historyAccepted, historyBest = sa.main(arguments.temperature, 1, arguments.alpha, neighbourProb, arguments.seed)
        if not sa.solution.checkIfLegal(sa.input):
            print("legal False")

    for ind in range(len(neighbourProb)):
        csvDict[f'move_{ind}_accepted'] = sa.acceptedMovesCounter[ind]
        csvDict[f'move_{ind}_increasings'] = sa.improvingMovesCounter[ind]
        csvDict[f'move_{ind}_gains'] = sa.acceptedMovesGain[ind]/sa.improvingMovesCounter[ind] if sa.improvingMovesCounter[ind] != 0 else 0
        csvDict[f'move_{ind}_count'] = sa.movesCount[ind]

    csvDict['time to optimum'] = time.time() - start_time

    return {'pickle': {}, 'csv': csvDict}


def getSolutionToStore(bestSolution, historyAccepted, historyBest, sa):
    solution = {
        'patientAppointments': bestSolution.patientAppointments,
        'startDays': bestSolution.startDays,
        'historyAccepted': historyAccepted,
        'historyBest': historyBest,
        'acceptedMovesCounter': sa.acceptedMovesCounter,
        'improvingMovesCounter': sa.improvingMovesCounter,
        'acceptedMovesGain': sa.acceptedMovesGain
    }

    return solution