#from readData import readFile, readData, getWindowsSet
from readGeneratedData import readFile, readData, getWindowsSet
import copy
import time
from BatchSimulatedAnnealing.Input import Input
from BatchSimulatedAnnealing.BatchSimulatedAnnealing import BatchSimulatedAnnealing
import argparse
import os 

def algorithmFirstFit(inputData, patientsDaily, windowSet, beamMatchedMachines, assignment, startDays):
    for patient in patientsDaily:
        twPref = inputData.patientInfo[patient]['twPref']
        if twPref is not None:
            windowSet.remove(twPref)
            windowSet.insert(0, twPref)
        else:
            windowSet.sort()
        #print("patient: ", patient.id)
        # Iterazione sui pazienti
        #for k, patient in data["patients"].items():
        assigned_all_fractions = False  # Flag per verificare se tutte le frazioni del paziente sono state assegnate

        for start_day in range(inputData.patientInfo[patient]['dMin'], inputData.daysQty):
            if inputData.patientInfo[patient]['allowedDays'][start_day] == 0:
                continue
            
            #TODO ordinare i gruppi di BM machines per capacità residua (e anche le macchine all'interno dei gruppi)
            #nuovo wrapper in cui ciclo sulle matched machine: se nono trovo tutto un assegnamento con un blocco di matched machines, provo con un altro blocco, prima di provare con un nuovo giorno
            for matchedMachines in beamMatchedMachines:
                # machines = patient.getOrderedAllowedMachines(matchedMachines)
                machines = [machine for machine in matchedMachines if inputData.machineEligibility[patient][machine] == 2]
                machines += [machine for machine in matchedMachines if inputData.machineEligibility[patient][machine] == 1]
                if len(machines) == 0:
                    continue
                temp_assignment = copy.deepcopy(assignment)
                temp_startDays = copy.deepcopy(startDays)
                temp_bin_capacity = copy.deepcopy(inputData.machinesCapacity)
                previous_day = None
                success = True

                # Iterazione sulle frazioni del paziente
                for fraction in range(inputData.patientInfo[patient]['numFractions']):
                    assigned = False

                    # Cerca il primo giorno e macchina disponibili che rispettano i vincoli
                    for d in range(start_day, inputData.daysQty):
                        if fraction == 0 and inputData.patientInfo[patient]['allowedDays'][d] == 0:
                            continue

                        if (previous_day is not None and d != previous_day + 1):
                            continue

                        # probabilmente fare un if d > previous_day + 1 then break, per evitarsi cicli inutili se è andato oltre il giorno successivo
                        if (previous_day is not None and d > previous_day + 1) or d >= inputData.daysQty:
                            break
                        
                        for machine in machines:
                            for window in windowSet:
                                # if machine.id in temp_bin_capacity[d] and temp_bin_capacity[d][machine.id][window] >= patient.getFractionLength(fraction): #temp_bin_capacity[d][machine] >= fraction
                                # inputData.machinesCapacity[dayId][(machineId*windows_num)+windowId]
                                fractionLenght = inputData.patientInfo[patient]['fractionsDuration'][fraction]
                                if temp_bin_capacity[d][(machine*inputData.timeWindowsQty)+window] >= fractionLenght: 
                                    temp_assignment[d][patient] = [(machine*inputData.timeWindowsQty)+window, fractionLenght]
                                    if fraction == 0:
                                        temp_startDays[patient] = d
                                    #temp_assignment[(fraction, patient.id)] = (window, machine.id, d, fractionLenght)
                                    temp_bin_capacity[d][(machine*inputData.timeWindowsQty)+window] -= fractionLenght
                                    previous_day = d
                                    assigned = True
                                    break
                            if assigned == True:
                                break
                        if assigned:
                            break

                    if not assigned:
                        success = False
                        break
                if success:
                    break

            if success:  # Se tutte le frazioni sono state assegnate, aggiorna i dati effettivi
                assignment = temp_assignment
                startDays = temp_startDays
                inputData.machinesCapacity = temp_bin_capacity
                assigned_all_fractions = True
                break

        if not assigned_all_fractions:
            # Aggiungi pazienti non assegnati alla lista
            #patients_exceeding_limit.append(patient)
            print(f"Errore: Non è possibile assegnare tutte le frazioni del paziente {patient}.")
            print(f"  Giorno di arrivo: {inputData.patientInfo[patient]['dMin']}")
            #print(f"  Macchine disponibili: {patient.getOrderedAllowedMachines()}")
            return None, None
        
    return assignment, startDays

def heuristicFirstFit(inputData: Input, weights, neighbourSize, startT, kMax, alpha, neighbourProb, seed):
    patientsBatch = [[patient for ind, patientsProtocol in inputData.patientsGroupedByProtocol.items() for patient in patientsProtocol if inputData.patientInfo[patient]['dMin'] == day] for day in range(inputData.daysQty)]
    patientsBatch = list(filter(None, patientsBatch))

    beamMatchedMachines = [[machineId for machineId in range(inputData.machinesQty) if inputData.machineBeamMatching[machineId][m2Id] != 0] for m2Id in range(inputData.machinesQty)]
    temp_beamMatchedMachines = []
    for el in beamMatchedMachines:
        if el not in temp_beamMatchedMachines:
            temp_beamMatchedMachines.append(el)
    beamMatchedMachines = temp_beamMatchedMachines   
    beamMatchedMachines.sort(key=lambda x: len(x), reverse=True)

    windowSet = [el for el in range(inputData.timeWindowsQty)]
    start_time = time.time()

    assignment = [[[None, None] for k in range(len(inputData.patientInfo))] for i in range(inputData.daysQty)]
    startDays = [None for k in range(len(inputData.patientInfo))]

    cumulativeObj = 0
    cumulative_notOpt = 0

    acceptedMovesCounter = [0 for _ in range(5)]
    improvingMovesCounter = [0 for _ in range(5)]
    acceptedMovesGain = [0 for _ in range(5)]
    movesCount = [0 for _ in range(5)]

    for patientsDaily in patientsBatch:
        inputData.patientsIdList = patientsDaily
        assignment, startDays = algorithmFirstFit(inputData, patientsDaily, windowSet, beamMatchedMachines, assignment, startDays)
        if assignment is None:
            return 100000, None, None, 'first_fit', None
        sa = BatchSimulatedAnnealing(None, None, weights, neighbourSize, inputData, {'patientAppointments': assignment, 'startDays': startDays}, False)
        tempObj = sa.fitness.objective
        sa.main(startT, kMax, alpha, neighbourProb, seed)
        for ind in range(5):
            acceptedMovesCounter[ind] += sa.acceptedMovesCounter[ind]
            improvingMovesCounter[ind] += sa.improvingMovesCounter[ind]
            acceptedMovesGain[ind] += sa.acceptedMovesGain[ind]
            movesCount[ind] += sa.movesCount[ind]
        # print(f"obj = {tempObj}, miglioramento = {tempObj-sa.fitness.objective}")
        assignment = sa.solution.patientAppointments
        startDays = sa.solution.startDays
        inputData.machinesCapacity = sa.solution.residualCapacity
        cumulativeObj += sa.fitness.objective-1

    elapsed_time = time.time() - start_time
    # print('cumulative obj:', cumulativeObj+1)
    inputData.patientsIdList = [el for el in range(inputData.patientsQty)]
    sa = BatchSimulatedAnnealing(None, None, weights, neighbourSize, inputData, {'patientAppointments': assignment, 'startDays': startDays}, False)
    
    sa.acceptedMovesCounter = acceptedMovesCounter
    sa.improvingMovesCounter = improvingMovesCounter
    sa.acceptedMovesGain = acceptedMovesGain
    sa.movesCount = movesCount

    print('legal', sa.solution.checkIfLegal(inputData))
    # print('obj', sa.fitness.objective)
    print('elapsed time', elapsed_time)
    return sa, 'first_fit', elapsed_time

def algorithmBestFit(inputData, patientsDaily, windowSet, beamMatchedMachines, assignment, startDays):
    def assign_patient_fractions(patient, fractions, assignment, startDays, bin_capacity, start_day, machines, windowSet):
        previous_day = None
        for fraction in fractions:
            best_day = None
            best_machine = None
            best_window = None
            min_residual_capacity = float('inf')
            fractionLenght = inputData.patientInfo[patient]['fractionsDuration'][fraction]

            for d in range(start_day, inputData.daysQty):
                if d < inputData.patientInfo[patient]['dMin'] or (fraction == 0 and inputData.patientInfo[patient]['allowedDays'][d] == 0):
                    continue

                if previous_day is not None and d != previous_day + 1:
                    continue

                for machine in machines:
                    for window in windowSet:
                        if bin_capacity[d][(machine*inputData.timeWindowsQty)+window] >= fractionLenght:
                            residual_capacity = bin_capacity[d][(machine*inputData.timeWindowsQty)+window] - fractionLenght

                            if residual_capacity < min_residual_capacity:
                                best_day = d
                                best_machine = machine
                                best_window = window
                                min_residual_capacity = residual_capacity

                # Da mettere se devo confrontare solamente le macchine del primo giorno disponibile
                if best_day == d:
                    break

            if best_day is None or best_machine is None or best_window is None:
                return False

            previous_day = best_day
            assignment[best_day][patient] = [(best_machine*inputData.timeWindowsQty)+best_window, fractionLenght]
            if fraction == 0:
                startDays[patient] = best_day
            bin_capacity[best_day][(best_machine*inputData.timeWindowsQty)+best_window] -= fractionLenght
            start_day = best_day + 1  # Passa al giorno successivo

        return True

    def assign_with_backtrack(patient, fractions, assignment, startDays, windowSet):
        twPref = inputData.patientInfo[patient]['twPref']
        if twPref is not None:
            windowSet.remove(twPref)
            windowSet.insert(0, twPref)
        else:
            windowSet.sort()

        for start_day in range(inputData.patientInfo[patient]['dMin'], inputData.daysQty):
            if inputData.patientInfo[patient]['allowedDays'][start_day] == 0:
                continue

            for matchedMachines in beamMatchedMachines:
                #machines = patient.getOrderedAllowedMachines(matchedMachines)
                machines = [machine for machine in matchedMachines if inputData.machineEligibility[patient][machine] == 2]
                machines += [machine for machine in matchedMachines if inputData.machineEligibility[patient][machine] == 1]
                if len(machines) == 0:
                    continue

                temp_assignment = copy.deepcopy(assignment) #assignment.copy()
                temp_bin_capacity = copy.deepcopy(inputData.machinesCapacity) #{d: bin_capacity[d].copy() for d in bin_capacity}
                temp_startDays = copy.deepcopy(startDays)

                if assign_patient_fractions(patient, fractions, temp_assignment, temp_startDays, temp_bin_capacity, start_day, machines, windowSet):
                    assignment = copy.deepcopy(temp_assignment)
                    startDays = copy.deepcopy(temp_startDays)
                    inputData.machinesCapacity = copy.deepcopy(temp_bin_capacity)
                    return True, assignment, startDays

        return False, assignment, startDays
    
    
    for patient in patientsDaily:
        fractions = list(range(inputData.patientInfo[patient]['numFractions']))
        bool_value, assignment, startDays = assign_with_backtrack(patient, fractions, assignment, startDays, windowSet)
        if not bool_value:
            print(f"Errore: Non è possibile assegnare tutte le frazioni del paziente {patient}.")
            return None, None
    return assignment, startDays

def heuristicBestFit(inputData: Input, weights, neighbourSize, startT, kMax, alpha, neighbourProb, seed):
    start_time = time.time()
    patientsBatch = [[patient for ind, patientsProtocol in inputData.patientsGroupedByProtocol.items() for patient in patientsProtocol if inputData.patientInfo[patient]['dMin'] == day] for day in range(inputData.daysQty)]
    patientsBatch = list(filter(None, patientsBatch))
    
    beamMatchedMachines = [[machineId for machineId in range(inputData.machinesQty) if inputData.machineBeamMatching[machineId][m2Id] != 0] for m2Id in range(inputData.machinesQty)]
    temp_beamMatchedMachines = []
    for el in beamMatchedMachines:
        if el not in temp_beamMatchedMachines:
            temp_beamMatchedMachines.append(el)
    beamMatchedMachines = temp_beamMatchedMachines   
    beamMatchedMachines.sort(key=lambda x: len(x), reverse=True)

    windowSet = [el for el in range(inputData.timeWindowsQty)]

    assignment = [[[None, None] for k in range(len(inputData.patientInfo))] for i in range(inputData.daysQty)]
    startDays = [None for k in range(len(inputData.patientInfo))]
    cumulativeObj = 0

    acceptedMovesCounter = [0 for _ in range(5)]
    improvingMovesCounter = [0 for _ in range(5)]
    acceptedMovesGain = [0 for _ in range(5)]
    movesCount = [0 for _ in range(5)]

    for patientsDaily in patientsBatch:
        inputData.patientsIdList = patientsDaily
        assignment, startDays = algorithmBestFit(inputData, patientsDaily, windowSet, beamMatchedMachines, assignment, startDays)
        if assignment is None:
            return 100000, None, None, 'best_fit', None
        sa = BatchSimulatedAnnealing(None, None, weights, neighbourSize, inputData, {'patientAppointments': assignment, 'startDays': startDays}, False)
        tempObj = sa.fitness.objective
        sa.main(startT, kMax, alpha, neighbourProb, seed)
        for ind in range(5):
            acceptedMovesCounter[ind] += sa.acceptedMovesCounter[ind]
            improvingMovesCounter[ind] += sa.improvingMovesCounter[ind]
            acceptedMovesGain[ind] += sa.acceptedMovesGain[ind]
            movesCount[ind] += sa.movesCount[ind]
        # print(f"obj = {tempObj}, miglioramento = {tempObj-sa.fitness.objective}")
        assignment = sa.solution.patientAppointments
        startDays = sa.solution.startDays
        inputData.machinesCapacity = sa.solution.residualCapacity
        cumulativeObj += sa.fitness.objective-1

    elapsed_time = time.time() - start_time
    # print('cumulative obj:', cumulativeObj+1)
    inputData.patientsIdList = [el for el in range(inputData.patientsQty)]
    sa = BatchSimulatedAnnealing(None, None, weights, neighbourSize, inputData, {'patientAppointments': assignment, 'startDays': startDays}, False)
    
    sa.acceptedMovesCounter = acceptedMovesCounter
    sa.improvingMovesCounter = improvingMovesCounter
    sa.acceptedMovesGain = acceptedMovesGain
    sa.movesCount = movesCount

    print('legal', sa.solution.checkIfLegal(inputData))
    # print('obj', sa.fitness.objective)
    print('elapsed time', elapsed_time)
    return sa, 'best_fit', elapsed_time

def benchmark_daily_SA(arguments, weightsAlpha):
    objWeights = [w for w in weightsAlpha[arguments.obj].values()]

    # Input
    inputFile = f'BatchSimulatedAnnealing/data/{arguments.gen}/{arguments.gen}_{arguments.instance}.pickle'
    #solutionFile = f'./solutions/{arguments.heuristic}/{arguments.instance}_obj_{arguments.obj}.pickle'

    # instanceCode = os.path.splitext(os.path.basename(arguments.instance))[0]
    # solutionFile = f'BatchSimulatedAnnealing/solutions/{arguments.heuristic}/{instanceCode}_obj_{arguments.objective}.pickle'
    # Parameters
    neighbourProb = [
        arguments.shiftTwProb,
        arguments.shiftMachineProb,
        arguments.swapTwProb,
        arguments.swapMachineProb,
        arguments.shiftDaysProb,
    ]
    normFactor = sum(neighbourProb)
    neighbourProb = [el/normFactor for el in neighbourProb]

    startTemperature = arguments.temperature
    kMax = 6000
    alpha = arguments.alpha
    neighbourSizes = {
        'twDays': arguments.twDays, 
        'twShift': arguments.twShift, 
        'machineDays': arguments.machineDays, 
        'machineShift': arguments.machineShift
    }
    seed = arguments.seed

    print(arguments)

    inputData = Input(inputFile)
    if arguments.heuristic == 'FirstFit':
        sa, _, timeElapsed = heuristicFirstFit(inputData, objWeights, neighbourSizes, startTemperature, kMax, alpha, neighbourProb, seed)
    else:
        sa, _, timeElapsed = heuristicBestFit(inputData, objWeights, neighbourSizes, startTemperature, kMax, alpha, neighbourProb, seed)

    f_obj = [row.sum() for row in sa.fitness.objectiveMatrix.transpose()]

    sol_to_store = getSolutionToStore(sa.solution, sa)
    print("legal", sa.solution.checkIfLegal(sa.input))

    csvDict = {
        'obj': arguments.obj,
        'code': arguments.gen,
        'instance': arguments.instance,
        'time to optimum': timeElapsed,
        'objective': sa.fitness.objective,
        'f1': f_obj[0],
        'f2': f_obj[1],
        'f3': f_obj[2],
        'f4': f_obj[3],
        'f5': f_obj[4],
        'f6': f_obj[5],
        'seed': arguments.seed,
        'startHeuristic': arguments.heuristic,
        'feasible': sa.solution.checkIfLegal(sa.input)
    }
    for ind in range(len(neighbourProb)):
        csvDict[f'move_{ind}_accepted'] = sa.acceptedMovesCounter[ind]
        csvDict[f'move_{ind}_increasings'] = sa.improvingMovesCounter[ind]
        csvDict[f'move_{ind}_gains'] = sa.acceptedMovesGain[ind]
        csvDict[f'move_{ind}_count'] = sa.movesCount[ind]

    return {'pickle': sol_to_store, 'csv': csvDict}


def getSolutionToStore(bestSolution, sa):
    solution = {
        'patientAppointments': bestSolution.patientAppointments,
        'startDays': bestSolution.startDays,
        # 'historyAccepted': historyAccepted,
        # 'historyBest': historyBest,
        'acceptedMovesCounter': sa.acceptedMovesCounter,
        'improvingMovesCounter': sa.improvingMovesCounter,
        'acceptedMovesGain': sa.acceptedMovesGain
    }

    return solution


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Solve different instances of RTSP')
    #-i $INSTANCE --seed ${SEED} ${CONFIG_PARAMS}
    parser.add_argument('-i', dest='instance', action='store',
                        help='instance number', type=str, default='BatchSimulatedAnnealing/data/16_2/16_2_0.pickle')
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

    benchmark_daily_SA(args)



# if __name__ == '__main__':
#     objWeightsCombinations = [
#         [50, 100, 1, 0, 10, 10],
#         [50, 100, 1, 1, 0, 0],
#         [100, 0, 1, 0, 10, 0],
#         [100, 0, 1, 5, 10, 10]
#     ]

#     objWeights = objWeightsCombinations[0]
#     # Parameters
#     neighbourProb = [0.25, 0.25, 0.25, 0.25, 0]

#     normFactor = sum(neighbourProb)
#     neighbourProb = [el/normFactor for el in neighbourProb]

#     startT = 10
#     kMax = 5000
#     alpha = 0.8
#     neighbourSizes = {
#         'twDays': 1, 
#         'twShift': 1, 
#         'machineDays': 1, 
#         'machineShift': 1
#     }
#     seed = 42

#     for lambdaValue in [16,18]:
#         print(f'lambda = {lambdaValue}')
#         for window in [2,4]:
#             print(f'window number = {window}')
#             for instance in range(20):
#                 print(f'instance number = {instance}')
#                 inputData = Input(f'BatchSimulatedAnnealing/data/{lambdaValue}_{window}/{lambdaValue}_{window}_{instance}.pickle')
#                 objective, assignment, startDays, _, timeElapsed = heuristicBestFit(inputData, objWeights, neighbourSizes, startT, kMax, alpha, neighbourProb, seed)
                # instanceFile = f'data/avg{lambdaValue}_{window}windows/problem_instance_v2_{instance}.csv'
                # dataFromFile = readFile(instanceFile)
                # data = readData(instanceFile)
                # windowSet = getWindowsSet(dataFromFile)
                # old_assignment, _, _ = OLD_heuristicBestFit(data, windowSet, None)
                # cost = calculateCosts(old_assignment, data)
                # print(cost)
                # solution = getSolutionToStore(data, old_assignment, dataFromFile['number_windows'])

                # if solution['startDays'] != startDays:
                #     print('Diversi risultati')
                
                # if solution['patientAppointments'] != assignment:
                #     print(f'assegnamenti diversi: {lambdaValue}_{window}_{instance}')