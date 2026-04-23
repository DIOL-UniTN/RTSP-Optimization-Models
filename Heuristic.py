import argparse
from ortools.linear_solver import pywraplp
#from readData import readFile, readData, getWindowsSet
from readGeneratedData import readFile, readData, getWindowsSet
import random
import copy
import time
import mip

def heuristicFirstFit(data, windowSet, args):
    # dataFromFile = readFile(args.instance_file)
    # data = readData(args.instance_file)

    timeWindows = copy.deepcopy(data.timeWindows)
    daysList = list(data.days.values())
    # windowSet = getWindowsSet(dataFromFile)
    patientsList = list(data.patients.values())
    patientsBatch = [[patient for patient in patientsList if patient.minimumDay == day.id] for day in daysList]

    start_time = time.time()
    assignment = {}
    max_day = max([d.id for d in daysList])
    #max_day = max(data["bin_days"].keys())
    patients_exceeding_limit = []
    treatmentsList = list(data.treatments.values())
    treatmentsList.sort(key=lambda x: x.priority)

    bin_days = {day.id: {machine.id: {w: timeWindows[f"{day.id}_{machine.id}_{w}"].getAvailableMinutes() for w in windowSet} for machine in data.machines.values()} for day in daysList}

    for patientsDaily in patientsBatch:
        for treatment in treatmentsList:
            patients_protocol = [p for p in patientsDaily if p.treatmentProtocol.id == treatment.id]
            patients_protocol.sort(key=lambda x: x.targetDay)

            for patient in patients_protocol:
                if patient.getPreferredTimeWindow() is not None:
                    windowSet.remove(patient.getPreferredTimeWindow())
                    windowSet.insert(0, patient.getPreferredTimeWindow())
                else:
                    windowSet.sort()
                #print("patient: ", patient.id)
                # Iterazione sui pazienti
                #for k, patient in data["patients"].items():
                assigned_all_fractions = False  # Flag per verificare se tutte le frazioni del paziente sono state assegnate

                for start_day in range(patient.minimumDay, max_day + 1):
                    if start_day not in patient.getAllowedDaysIndexes():
                        continue
                    
                    #TODO ordinare i gruppi di BM machines per capacità residua (e anche le macchine all'interno dei gruppi)
                    #nuovo wrapper in cui ciclo sulle matched machine: se nono trovo tutto un assegnamento con un blocco di matched machines, provo con un altro blocco, prima di provare con un nuovo giorno
                    for matchedMachines in data.allBM:
                        machines = patient.getOrderedAllowedMachines(matchedMachines)
                        if len(machines) == 0:
                            continue
                        temp_assignment = {}
                        temp_bin_capacity = copy.deepcopy(bin_days)
                        previous_day = None
                        success = True

                        # Iterazione sulle frazioni del paziente
                        for fraction in patient.getFractions():
                            assigned = False

                            # Cerca il primo giorno e macchina disponibili che rispettano i vincoli
                            for d in range(start_day, max_day + 1):
                                if fraction == 0 and d not in patient.getAllowedDaysIndexes():
                                    continue

                                if (previous_day is not None and d != previous_day + 1):
                                    continue

                                # probabilmente fare un if d > previous_day + 1 then break, per evitarsi cicli inutili se è andato oltre il giorno successivo
                                if (previous_day is not None and d > previous_day + 1) or d > max_day:
                                    break
                                
                                for machine in machines:
                                    for window in windowSet:
                                        if machine.id in temp_bin_capacity[d] and temp_bin_capacity[d][machine.id][window] >= patient.getFractionLength(fraction): #temp_bin_capacity[d][machine] >= fraction
                                            temp_assignment[(fraction, patient.id)] = (window, machine.id, d, patient.getFractionLength(fraction))
                                            temp_bin_capacity[d][machine.id][window] -= patient.getFractionLength(fraction) #temp_bin_capacity[d][machine][window] -= fraction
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
                        assignment.update(temp_assignment)
                        bin_days = temp_bin_capacity
                        assigned_all_fractions = True
                        break

                if not assigned_all_fractions:
                    # Aggiungi pazienti non assegnati alla lista
                    patients_exceeding_limit.append(patient.id)
                    print(f"Errore: Non è possibile assegnare tutte le frazioni del paziente {patient.id}.")
                    print(f"  Giorno di arrivo: {patient.minimumDay}")
                    print(f"  Macchine disponibili: {patient.getOrderedAllowedMachines()}")
                    return None, 'first_fit', None

    elapsed_time = int((time.time() - start_time) * 1000)
    return assignment, 'first_fit', elapsed_time


def heuristicBestFit(data, windowSet, args):
    # dataFromFile = readFile(args.instance_file)
    # data = readData(args.instance_file)

    timeWindows = copy.deepcopy(data.timeWindows)
    daysList = list(data.days.values())
    # windowSet = getWindowsSet(dataFromFile)
    patientsList = list(data.patients.values())
    patientsBatch = [[patient for patient in patientsList if patient.minimumDay == day.id] for day in daysList]

    # start_time = time.time()
    # assignment = {}
    max_day = max([d.id for d in daysList])
    # patients_exceeding_limit = []

    bin_days = {day.id: {machine.id: {w: timeWindows[f"{day.id}_{machine.id}_{w}"].getAvailableMinutes() for w in windowSet} for machine in data.machines.values()} for day in daysList}

    def assign_patient_fractions(patient, id_patient, fractions, assignment, bin_capacity, start_day, machines, windowSet):
        previous_day = None
        for fraction in fractions:
            best_day = None
            best_machine = None
            best_window = None
            min_residual_capacity = float('inf')

            for d in range(start_day, max_day + 1):
                if d < patient.minimumDay or (fraction == 0 and d not in patient.getAllowedDaysIndexes()):
                    continue

                if previous_day is not None and d != previous_day + 1:
                    continue

                for machine in machines:
                    for window in windowSet:
                        if machine.id in bin_days[d] and bin_capacity[d][machine.id][window] >= patient.getFractionLength(fraction):
                            residual_capacity = bin_capacity[d][machine.id][window] - patient.getFractionLength(fraction)

                            if residual_capacity < min_residual_capacity:
                                best_day = d
                                best_machine = machine.id
                                best_window = window
                                min_residual_capacity = residual_capacity

                # Da mettere se devo confrontare solamente le macchine del primo giorno disponibile
                if best_day == d:
                    break

            if best_day is None or best_machine is None or best_window is None:
                return False

            previous_day = best_day
            assignment[(fraction, id_patient)] = (best_window, best_machine, best_day, patient.getFractionLength(fraction))
            bin_capacity[best_day][best_machine][best_window] -= patient.getFractionLength(fraction)
            start_day = best_day + 1  # Passa al giorno successivo

        return True

    def assign_with_backtrack(patient, id_patient, fractions, assignment, bin_capacity):
        if patient.getPreferredTimeWindow() is not None:
            windowSet.remove(patient.getPreferredTimeWindow())
            windowSet.insert(0, patient.getPreferredTimeWindow())
        else:
            windowSet.sort()

        for start_day in range(patient.minimumDay, max_day + 1):
            if start_day not in patient.getAllowedDaysIndexes():
                continue

            for matchedMachines in data.allBM:
                machines = patient.getOrderedAllowedMachines(matchedMachines)
                if len(machines) == 0:
                    continue

                temp_assignment = copy.deepcopy(assignment) #assignment.copy()
                temp_bin_capacity = copy.deepcopy(bin_capacity) #{d: bin_capacity[d].copy() for d in bin_capacity}

                if assign_patient_fractions(patient, id_patient, fractions, temp_assignment, temp_bin_capacity, start_day, machines, windowSet):
                    assignment.update(copy.deepcopy(temp_assignment))
                    bin_capacity = copy.deepcopy(temp_bin_capacity)
                    # for d in bin_capacity:
                    #     bin_capacity[d] = temp_bin_capacity[d]
                    return True, bin_capacity

        return False, bin_capacity

    start_time = time.time()
    bin_capacity = copy.deepcopy(bin_days) #{d: bin_days[d].copy() for d in bin_days}
    assignment = {}

    treatmentsList = list(data.treatments.values())
    treatmentsList.sort(key=lambda x: x.priority)

    for patientsDaily in patientsBatch:
        for treatment in treatmentsList:
            patients_protocol = [p for p in patientsDaily if p.treatmentProtocol.id == treatment.id]
            patients_protocol.sort(key=lambda x: x.targetDay)

            for patient in patients_protocol:
                fractions = patient.getFractions()
                bool_value, bin_capacity = assign_with_backtrack(patient, patient.id, fractions, assignment, bin_capacity)
                if not bool_value:
                    print(f"Errore: Non è possibile assegnare tutte le frazioni del paziente {patient.id}.")
                    return None, 'best_fit', None

    elapsed_time = int((time.time() - start_time) * 1000)
    return assignment, 'best_fit', elapsed_time

def calculateCosts(assignment, alphas, data, windowSet, args):
    f_1 = {}
    f_2 = {}
    f_3 = {}
    f_4 = {}
    f_5 = {}
    f_6 = {}
    
    alpha_1 = alphas[args.obj]['alpha_1']
    alpha_2 = alphas[args.obj]['alpha_2']
    alpha_3 = alphas[args.obj]['alpha_3']
    alpha_4 = alphas[args.obj]['alpha_4']
    alpha_5 = alphas[args.obj]['alpha_5']
    alpha_6 = alphas[args.obj]['alpha_6']

    # print('alpha1', alpha_1)
    # print('alpha2', alpha_2)
    # print('alpha3', alpha_3)
    # print('alpha4', alpha_4)
    # print('alpha5', alpha_5)
    # print('alpha6', alpha_6)

    for patient in data.patients.values():
        _, _, startDay, _ = assignment[(0, patient.id)]
        f_1[patient.id] = (startDay - patient.minimumDay) * patient.getPriorityWeight()
        f_2[patient.id] = (startDay - patient.targetDay) * patient.getPriorityWeight() if startDay >= patient.targetDay else 0
        switch = 0
        preferredViolationCost = 0
        prev_window = None
        prev_machine = None
        nonPreferredMachines = 0
        partiallyBeamMatchedSwitch = 0
        for fraction in patient.getFractions():
            window, machine, day, duration = assignment[(fraction, patient.id)]
            if prev_window is not None and prev_window != window:
                switch += 1
            prev_window = window
            preferredViolationCost += abs(window - patient.getPreferredTimeWindow()) if patient.getPreferredTimeWindow() != None else 0
            nonPreferredMachines += 1 if data.machines[machine] not in patient.getPreferredMachines() else 0
            # for c_bm in data.completelyBM:
            #     for m in c_bm:
            #count when passing to a partially beam matched machine
            if prev_machine is not None:
                for c_bm in data.completelyBM:
                    if data.machines[prev_machine] in c_bm:
                       partiallyBeamMatchedSwitch += 1 if data.machines[machine] not in c_bm else 0
                       break
            prev_machine = machine

        f_3[patient.id] = switch
        f_4[patient.id] = preferredViolationCost
        f_5[patient.id] = nonPreferredMachines
        f_6[patient.id] = partiallyBeamMatchedSwitch
    

    # v[(p.id, f)] == sum(q[(p.id, m.id, d.id, f)] for d in data.days.values() for m in data.machines.values() if m not in p.getPreferredMachines())
    # sum(v[(p.id, f)] for f in p.getfractions())

    f_1_tot = sum(f_1[p.id] for p in data.patients.values())
    f_2_tot = sum(f_2[p.id] for p in data.patients.values())
    f_3_tot = sum(f_3[p.id] for p in data.patients.values())
    f_4_tot = sum(f_4[p.id] for p in data.patients.values())
    f_5_tot = sum(f_5[p.id] for p in data.patients.values())
    f_6_tot = sum(f_6[p.id] for p in data.patients.values())

    # print(f'f_1 sum: {f_1_tot}')
    # print(f'f_2 sum: {f_2_tot}')
    # print(f'f_3 sum: {f_3_tot}')
    # print(f'f_4 sum: {f_4_tot}')
    # print(f'f_5 sum: {f_5_tot}')
    # print(f'f_6 sum: {f_6_tot}')

    obj = (
        1 +
        f_1_tot*alpha_1 +
        f_2_tot*alpha_2 +
        f_3_tot*alpha_3 +
        f_4_tot*alpha_4 +
        f_5_tot*alpha_5 +
        f_6_tot*alpha_6
    )

    return obj, f_1_tot, f_2_tot, f_3_tot, f_4_tot, f_5_tot, f_6_tot



def verify_with_solver(assignment, alphas, data, windowSet, args):
    solver = pywraplp.Solver.CreateSolver('CPLEX_MIP')

    if not solver:
        return

    # dataFromFile = readFile(args.instance_file)
    # data = readData(args.instance_file)
    # windowSet = getWindowsSet(dataFromFile)

    x = {}
    t = {}
    q = {}
    z = {}
    u = {}
    y = {}
    v = {}
    s = {}
    f_1 = {}
    f_2 = {}
    f_3 = {}
    f_4 = {}
    f_5 = {}
    f_6 = {}
    alpha_1 = alphas[args.obj]['alpha_1']
    alpha_2 = alphas[args.obj]['alpha_2']
    alpha_3 = alphas[args.obj]['alpha_3']
    alpha_4 = alphas[args.obj]['alpha_4']
    alpha_5 = alphas[args.obj]['alpha_5']
    alpha_6 = alphas[args.obj]['alpha_6']

    print('alpha1', alpha_1)
    print('alpha2', alpha_2)
    print('alpha3', alpha_3)
    print('alpha4', alpha_4)
    print('alpha5', alpha_5)
    print('alpha6', alpha_6)

    for p in data.patients.values():
        for m in data.machines.values():
            for d in data.days.values():
                for w in windowSet:
                    x[(p.id, m.id, d.id, w)] = solver.IntVar(0, 1, f"x_{p.id}_{m.id}_{d.id}_{w}")
                    t[(p.id, m.id, d.id, w)] = solver.IntVar(0, 1, f"t_{p.id}_{m.id}_{d.id}_{w}")
                for f in p.getFractions():
                    q[(p.id, m.id, d.id, f)] = solver.IntVar(0, 1, f"q_{p.id}_{m.id}_{d.id}_{f}")

    #for p in data.patients.values():
        f_1[p.id] = solver.IntVar(0, solver.infinity(), f"f_1_{p.id}")
        f_2[p.id] = solver.IntVar(0, solver.infinity(), f"f_2_{p.id}")
        f_3[p.id] = solver.IntVar(0, solver.infinity(), f"f_3_{p.id}")
        f_4[p.id] = solver.IntVar(0, solver.infinity(), f"f_4_{p.id}")
        f_5[p.id] = solver.IntVar(0, solver.infinity(), f"f_5_{p.id}")
        f_6[p.id] = solver.IntVar(0, solver.infinity(), f"f_6_{p.id}")
        for d in data.days.values():
            z[(p.id, d.id)] = solver.IntVar(0, 1, f"z_{p.id}_{d.id}")
            u[(p.id, d.id)] = solver.IntVar(0, windowSet[-1], f"u_{p.id}_{d.id}")
            for w in windowSet:
                y[(p.id, d.id, w)] = solver.IntVar(0, 1, f"y_{p.id}_{d.id}_{w}")
        for f in p.getFractions()[:-1]:
            v[(p.id, f)] = solver.IntVar(0, 1, f"v_{p.id}_{f}")
            s[(p.id, f)] = solver.IntVar(0, 1, f"s_{p.id}_{f}")
        v[(p.id, p.getFractions()[-1])] = solver.IntVar(0, 1, f"v_{p.id}_{p.getFractions()[-1]}")
    
    patient_constr_w = {}
    patient_constr_f = {}
    for (fracNum, patientId), (window, machine, day, fractionDuration) in assignment.items():
        patient_constr_w[(patientId, machine, day, window)] = True
        patient_constr_f[(patientId, machine, day, fracNum)] = True
        if fracNum == 0:
            solver.Add(t[(patientId, machine, day, window)] == 1)
        
        solver.Add(x[(patientId, machine, day, window)] == 1)
        solver.Add(q[(patientId, machine, day, fracNum)] == 1)


    days_list = list(data.days.values())
    q_sum = {}
    consecutive = {}
    prima = {}
    dopo = {}
    # Constraints for objective function
    for p in data.patients.values():
        # f_1 
        solver.Add(sum(q[(p.id, m.id, d.id, 0)] * (d.id - p.minimumDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.minimumDay) == f_1[p.id])
        # f_2 
        solver.Add(sum(q[(p.id, m.id, d.id, 0)] * (d.id - p.targetDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.targetDay) == f_2[p.id])
        # f_3 
        solver.Add(sum(z[(p.id, d.id)] for d in data.days.values()) == f_3[p.id])
        # f_4
        solver.Add(sum(u[(p.id, d.id)] for d in data.days.values()) == f_4[p.id])
        # f_5
        solver.Add(sum(v[(p.id, f)] for f in p.getFractions()) == f_5[p.id])
        # f_6 "Number of times the machine has been switched to a partialle matched one between fractions"
        solver.Add(sum(s[(p.id, f)] for f in p.getFractions()[:-1]) == f_6[p.id])

    # Constraints
    #for p in data.patients.values():
        for m in data.machines.values():
            for d in data.days.values():
                for w in windowSet:
                    if not patient_constr_w.get((p.id, m.id, d.id, w), False):
                        solver.Add(t[(p.id, m.id, d.id, w)] == 0)
                        solver.Add(x[(p.id, m.id, d.id, w)] == 0)
                for f in p.getFractions():
                    if not patient_constr_f.get((p.id, m.id, d.id, f), False):
                        solver.Add(q[(p.id, m.id, d.id, f)] == 0)

        fractions = p.getFractionsNumber()
        for matchedMachines in data.allBM:
                for f in range(fractions-1):
                    prev_d = days_list[0]
                    for d in days_list[1:]:
                        # constr 2 "Fractions must be consecutive by days and only on all beam matched machines"
                        solver.Add(
                            sum(q[(p.id, m.id, prev_d.id, f)] for m in matchedMachines) ==
                            sum(q[(p.id, m.id, d.id, f+1)] for m in matchedMachines)
                        )
                        prev_d = d
    
        for f in p.getFractions():
            # constr 3 "Fraction f must be scheduled at least and at most once"
            solver.Add(
                sum(q[(p.id, m.id, d.id, f)] for m in data.machines.values() for d in data.days.values()) == 1
            )

        for m in data.machines.values():
            for d in data.days.values():
                # constr 4 "The first fraction for patient p is scheduled on machine m on day d, in any window,"
                solver.Add(
                    q[(p.id, m.id, d.id, 0)] == 
                    sum(t[(p.id, m.id, d.id, w)] for w in windowSet)
                )
                for w in windowSet:
                    # constr 5 "Correct window w for the first fraction."
                    solver.Add(
                        t[(p.id, m.id, d.id, w)] <=
                        x[(p.id, m.id, d.id, w)]
                    )
                if (d.id > len(data.days) - p.getFractionsNumber() or d.id < p.minimumDay or d not in p.allowedDays): # Assumo d_min = 0
                    # constr 6
                    solver.Add(
                        q[(p.id, m.id, d.id, 0)] == 0
                    )
                for f in p.getFractions():
                    if (m not in p.getAllowedMachines() or (f < d.id and (d.id - f) > (len(data.days) - p.getFractionsNumber()))): 
                        # constr 7
                        solver.Add(
                            q[(p.id, m.id, d.id, f)] == 0
                        )
                solver.Add(
                    # constr 8
                    sum(x[(p.id, m.id, d.id, w)] for w in windowSet) ==
                    sum(q[(p.id, m.id, d.id, f)] for f in p.getFractions())
                )
        
        for ind_d in range(len(days_list)):
            d = days_list[ind_d]
            d_next = days_list[ind_d+1] if ind_d+1 < len(days_list) else None
            # constr 12
            solver.Add(
                sum(y[(p.id, d.id, w)] for w in windowSet) == 1
            )
            for w in windowSet:
                # constr 11
                solver.Add(
                    y[(p.id, d.id, w)] >=
                    sum(x[(p.id, m.id, d.id, w)] for m in data.machines.values())
                )
                if d_next != None:
                    # constr 13
                    solver.Add(
                        z[(p.id, d.id)] >=
                        y[(p.id, d.id, w)] - y[(p.id, d_next.id, w)]
                    )
                    # constr 14
                    solver.Add(
                        z[(p.id, d.id)] >=
                        y[(p.id, d_next.id, w)] - y[(p.id, d.id, w)]
                    )
            if p.twPref != None:
                # constr 15
                solver.Add(
                    u[(p.id, d.id)] == 
                    sum(x[(p.id, m.id, d.id, w)] * abs(w - p.twPref) for m in data.machines.values() for w in windowSet)
                )
            else:
                # constr 16
                solver.Add(
                    u[(p.id, d.id)] == 0
                )
        for f in range(p.getFractionsNumber()):
            for c_bm in data.completelyBM:
                if f+1 < p.getFractionsNumber():
                    # constr 17
                    solver.Add(
                        s[(p.id, f)] >=
                        sum(q[(p.id, m.id, d.id, f)] - q[(p.id, m.id, d.id, f+1)] for d in data.days.values() for m in c_bm)
                    )
            # constr 18
            solver.Add(
                v[(p.id, f)] ==
                sum(q[(p.id, m.id, d.id, f)] for d in data.days.values() for m in data.machines.values() if m not in p.getPreferredMachines())
            )


    for m in data.machines.values():
        for d in data.days.values():
            for w in windowSet:
                available = data.timeWindows[f"{d.id}_{m.id}_{w}"].capacity - data.timeWindows[f"{d.id}_{m.id}_{w}"].occupation
                available = available if available >= 0 else 0
                # constr 9
                solver.Add(
                    sum([(x[(p.id, m.id, d.id, w)] - t[(p.id, m.id, d.id, w)]) * p.getFractionDur() + t[(p.id, m.id, d.id, w)] * p.getFirstFractionDur() for p in data.patients.values()]) <= 
                    available
                )

    for treatment in data.treatments.values():
        patients_protocol = [p for p in data.patients.values() if p.treatmentProtocol.id == treatment.id]
        patients_protocol.sort(key=lambda x: x.targetDay)
        for ind_p in range(len(patients_protocol)-1):
            # constr 10
            solver.Add(
                sum(d.id*sum(q[(patients_protocol[ind_p].id, m.id, d.id, 0)] for m in data.machines.values()) for d in data.days.values()) <=
                sum(d.id*sum(q[(patients_protocol[ind_p+1].id, m.id, d.id, 0)] for m in data.machines.values()) for d in data.days.values())
            )


    solver.Minimize(
        solver.Sum(
            [1] +
            [f_1[p.id]*alpha_1 for p in data.patients.values()] +
            [f_2[p.id]*alpha_2 for p in data.patients.values()] +
            [f_3[p.id]*alpha_3 for p in data.patients.values()] +
            [f_4[p.id]*alpha_4 for p in data.patients.values()] +
            [f_5[p.id]*alpha_5 for p in data.patients.values()] +
            [f_6[p.id]*alpha_6 for p in data.patients.values()]
        )
    )

    # Objective: minimize the number of days used
    print(f"Solving with {solver.SolverVersion()}")
    # solver.EnableOutput()
    status = solver.Solve()
    if status == pywraplp.Solver.OPTIMAL:
        print("solved")
    elif status == pywraplp.Solver.FEASIBLE:
        print('feasible')
    elif status == pywraplp.Solver.INFEASIBLE:
        print('infeasible')
    else:
        print(status)


    if status == pywraplp.Solver.OPTIMAL or status == pywraplp.Solver.FEASIBLE:
        # for p in data.patients.values():
        #     print("Patient: ", p.id)
        #     for m in data.machines.values():
        #         for d in data.days.values():
        #             for w in windowSet:
        #                 if t[(p.id, m.id, d.id, w)].solution_value() == 1:
        #                     print(f"Starts on day {d.id}, machine {m.id} and window {w}")
        #                 if x[(p.id, m.id, d.id, w)].solution_value() == 1:
        #                     print(f"Fraction on day {d.id}, machine {m.id} and window {w}")

        f_1_tot = sum(f_1[p.id].solution_value() for p in data.patients.values())
        f_2_tot = sum(f_2[p.id].solution_value() for p in data.patients.values())
        f_3_tot = sum(f_3[p.id].solution_value() for p in data.patients.values())
        f_4_tot = sum(f_4[p.id].solution_value() for p in data.patients.values())
        f_5_tot = sum(f_5[p.id].solution_value() for p in data.patients.values())
        f_6_tot = sum(f_6[p.id].solution_value() for p in data.patients.values())

        print(f'f_1 sum: {f_1_tot}')
        print(f'f_2 sum: {f_2_tot}')
        print(f'f_3 sum: {f_3_tot}')
        print(f'f_4 sum: {f_4_tot}')
        print(f'f_5 sum: {f_5_tot}')
        print(f'f_6 sum: {f_6_tot}')

        print("Cost calculated with solver: ", solver.Objective().Value())
        #print(solver.WallTime())
        return f_1_tot, f_2_tot, f_3_tot, f_4_tot, f_5_tot, f_6_tot
    return (None for _ in range(6))



def warm_start_solver(assignment):
    solver = pywraplp.Solver.CreateSolver('CP-SAT')

    if not solver:
        return

    dataFromFile = readFile(args.instance_file)
    data = readData(args.instance_file)

    x = {}
    t = {}
    q = {}
    z = {}
    u = {}
    y = {}
    v = {}
    s = {}
    f_1 = {}
    f_2 = {}
    f_3 = {}
    f_4 = {}
    f_5 = {}
    f_6 = {}
    alpha_1 = args.alpha1
    alpha_2 = args.alpha2
    alpha_3 = args.alpha3
    alpha_4 = args.alpha4
    alpha_5 = args.alpha5
    alpha_6 = args.alpha6

    for p in data.patients.values():
        for m in data.machines.values():
            for d in data.days.values():
                for w in getWindowsSet(dataFromFile):
                    x[(p.id, m.id, d.id, w)] = solver.IntVar(0, 1, f"x_{p.id}_{m.id}_{d.id}_{w}")
                    t[(p.id, m.id, d.id, w)] = solver.IntVar(0, 1, f"t_{p.id}_{m.id}_{d.id}_{w}")
                for f in p.getFractions():
                    q[(p.id, m.id, d.id, f)] = solver.IntVar(0, 1, f"q_{p.id}_{m.id}_{d.id}_{f}")

    #for p in data.patients.values():
        f_1[p.id] = solver.IntVar(0, solver.infinity(), f"f_1_{p.id}")
        f_2[p.id] = solver.IntVar(0, solver.infinity(), f"f_2_{p.id}")
        f_3[p.id] = solver.IntVar(0, solver.infinity(), f"f_3_{p.id}")
        f_4[p.id] = solver.IntVar(0, solver.infinity(), f"f_4_{p.id}")
        f_5[p.id] = solver.IntVar(0, solver.infinity(), f"f_5_{p.id}")
        f_6[p.id] = solver.IntVar(0, solver.infinity(), f"f_6_{p.id}")
        for d in data.days.values():
            z[(p.id, d.id)] = solver.IntVar(0, 1, f"z_{p.id}_{d.id}")
            u[(p.id, d.id)] = solver.IntVar(0, getWindowsSet(dataFromFile)[-1], f"u_{p.id}_{d.id}")
            for w in getWindowsSet(dataFromFile):
                y[(p.id, d.id, w)] = solver.IntVar(0, 1, f"y_{p.id}_{d.id}_{w}")
        for f in p.getFractions()[:-1]:
            v[(p.id, f)] = solver.IntVar(0, 1, f"v_{p.id}_{f}")
            s[(p.id, f)] = solver.IntVar(0, 1, f"s_{p.id}_{f}")
        v[(p.id, p.getFractions()[-1])] = solver.IntVar(0, 1, f"v_{p.id}_{p.getFractions()[-1]}")
    
    patient_constr_w = {}
    patient_constr_f = {}
    for (fracNum, patientId), (window, machine, day) in assignment.items():
        patient_constr_w[(patientId, machine, day, window)] = True
        patient_constr_f[(patientId, machine, day, fracNum)] = True
        if fracNum == 0:
            solver.SetHint([t[(patientId, machine, day, window)]], [1])
        
        solver.SetHint([x[(patientId, machine, day, window)], q[(patientId, machine, day, fracNum)]], [1, 1])


    days_list = list(data.days.values())
    q_sum = {}
    consecutive = {}
    prima = {}
    dopo = {}
    # Constraints for objective function
    for p in data.patients.values():
        # f_1 
        solver.Add(sum(q[(p.id, m.id, d.id, 0)] * (d.id - p.minimumDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.minimumDay) == f_1[p.id])
        # f_2 
        solver.Add(sum(q[(p.id, m.id, d.id, 0)] * (d.id - p.targetDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.targetDay) == f_2[p.id])
        # f_3 
        solver.Add(sum(z[(p.id, d.id)] for d in data.days.values()) == f_3[p.id])
        # f_4
        solver.Add(sum(u[(p.id, d.id)] for d in data.days.values()) == f_4[p.id])
        # f_5
        solver.Add(sum(v[(p.id, f)] for f in p.getFractions()) == f_5[p.id])
        # f_6 "Number of times the machine has been switched to a partialle matched one between fractions"
        solver.Add(sum(s[(p.id, f)] for f in p.getFractions()[:-1]) == f_6[p.id])

    # Constraints
    #for p in data.patients.values():
        for m in data.machines.values():
            for d in data.days.values():
                for w in getWindowsSet(dataFromFile):
                    if not patient_constr_w.get((p.id, m.id, d.id, w), False):
                        solver.SetHint([t[(p.id, m.id, d.id, w)], x[(p.id, m.id, d.id, w)]], [0, 0])
                for f in p.getFractions():
                    if not patient_constr_f.get((p.id, m.id, d.id, f), False):
                        solver.SetHint([q[(p.id, m.id, d.id, f)]], [0])

        fractions = p.getFractionsNumber()
        for matchedMachines in data.allBM:
                for f in range(fractions-1):
                    prev_d = days_list[0]
                    for d in days_list[1:]:
                        # constr 2 "Fractions must be consecutive by days and only on all beam matched machines"
                        solver.Add(
                            sum(q[(p.id, m.id, prev_d.id, f)] for m in matchedMachines) ==
                            sum(q[(p.id, m.id, d.id, f+1)] for m in matchedMachines)
                        )
                        prev_d = d
    
        for f in p.getFractions():
            # constr 3 "Fraction f must be scheduled at least and at most once"
            solver.Add(
                sum(q[(p.id, m.id, d.id, f)] for m in data.machines.values() for d in data.days.values()) == 1
            )

        for m in data.machines.values():
            for d in data.days.values():
                # constr 4 "The first fraction for patient p is scheduled on machine m on day d, in any window,"
                solver.Add(
                    q[(p.id, m.id, d.id, 0)] == 
                    sum(t[(p.id, m.id, d.id, w)] for w in getWindowsSet(dataFromFile))
                )
                for w in getWindowsSet(dataFromFile):
                    # constr 5 "Correct window w for the first fraction."
                    solver.Add(
                        t[(p.id, m.id, d.id, w)] <=
                        x[(p.id, m.id, d.id, w)]
                    )
                if (d.id > len(data.days) - p.getFractionsNumber() or d.id < p.minimumDay or d not in p.allowedDays): # Assumo d_min = 0
                    # constr 6
                    solver.Add(
                        q[(p.id, m.id, d.id, 0)] == 0
                    )
                for f in p.getFractions():
                    if (m not in p.getAllowedMachines() or (f < d.id and (d.id - f) > (len(data.days) - p.getFractionsNumber()))): 
                        # constr 7
                        solver.Add(
                            q[(p.id, m.id, d.id, f)] == 0
                        )
                solver.Add(
                    # constr 8
                    sum(x[(p.id, m.id, d.id, w)] for w in getWindowsSet(dataFromFile)) ==
                    sum(q[(p.id, m.id, d.id, f)] for f in p.getFractions())
                )
        
        for ind_d in range(len(days_list)):
            d = days_list[ind_d]
            d_next = days_list[ind_d+1] if ind_d+1 < len(days_list) else None
            # constr 12
            solver.Add(
                sum(y[(p.id, d.id, w)] for w in getWindowsSet(dataFromFile)) == 1
            )
            for w in getWindowsSet(dataFromFile):
                # constr 11
                solver.Add(
                    y[(p.id, d.id, w)] >=
                    sum(x[(p.id, m.id, d.id, w)] for m in data.machines.values())
                )
                if d_next != None:
                    # constr 13
                    solver.Add(
                        z[(p.id, d.id)] >=
                        y[(p.id, d.id, w)] - y[(p.id, d_next.id, w)]
                    )
                    # constr 14
                    solver.Add(
                        z[(p.id, d.id)] >=
                        y[(p.id, d_next.id, w)] - y[(p.id, d.id, w)]
                    )
            if p.twPref != None:
                # constr 15
                solver.Add(
                    u[(p.id, d.id)] == 
                    sum(x[(p.id, m.id, d.id, w)] * abs(w - p.twPref) for m in data.machines.values() for w in getWindowsSet(dataFromFile))
                )
            else:
                # constr 16
                solver.Add(
                    u[(p.id, d.id)] == 0
                )
        for f in range(p.getFractionsNumber()):
            for c_bm in data.completelyBM:
                if f+1 < p.getFractionsNumber():
                    # constr 17
                    solver.Add(
                        s[(p.id, f)] >=
                        sum(q[(p.id, m.id, d.id, f)] - q[(p.id, m.id, d.id, f+1)] for d in data.days.values() for m in c_bm)
                    )
            # constr 18
            solver.Add(
                v[(p.id, f)] ==
                sum(q[(p.id, m.id, d.id, f)] for d in data.days.values() for m in data.machines.values() if m not in p.getPreferredMachines())
            )


    for m in data.machines.values():
        for d in data.days.values():
            for w in getWindowsSet(dataFromFile):
                available = data.timeWindows[f"{d.id}_{m.id}_{w}"].capacity - data.timeWindows[f"{d.id}_{m.id}_{w}"].occupation
                available = available if available >= 0 else 0
                # constr 9
                solver.Add(
                    sum([(x[(p.id, m.id, d.id, w)] - t[(p.id, m.id, d.id, w)]) * p.getFractionDur() + t[(p.id, m.id, d.id, w)] * p.getFirstFractionDur() for p in data.patients.values()]) <= 
                    available
                )

    for treatment in data.treatments.values():
        patients_protocol = [p for p in data.patients.values() if p.treatmentProtocol.id == treatment.id]
        patients_protocol.sort(key=lambda x: x.targetDay)
        for ind_p in range(len(patients_protocol)-1):
            # constr 10
            solver.Add(
                sum(d.id*sum(q[(patients_protocol[ind_p].id, m.id, d.id, 0)] for m in data.machines.values()) for d in data.days.values()) <=
                sum(d.id*sum(q[(patients_protocol[ind_p+1].id, m.id, d.id, 0)] for m in data.machines.values()) for d in data.days.values())
            )


    solver.Minimize(
        solver.Sum(
            [1] +
            [f_1[p.id]*alpha_1 for p in data.patients.values()] +
            [f_2[p.id]*alpha_2 for p in data.patients.values()] +
            [f_3[p.id]*alpha_3 for p in data.patients.values()] +
            [f_4[p.id]*alpha_4 for p in data.patients.values()] +
            [f_5[p.id]*alpha_5 for p in data.patients.values()] +
            [f_6[p.id]*alpha_6 for p in data.patients.values()]
        )
    )

    # Objective: minimize the number of days used
    print(f"Solving with {solver.SolverVersion()}")
    # solver.EnableOutput()
    status = solver.Solve()
    if status == pywraplp.Solver.OPTIMAL:
        print("solved")
    elif status == pywraplp.Solver.FEASIBLE:
        print('feasible')
    elif status == pywraplp.Solver.INFEASIBLE:
        print('infeasible')
    else:
        print(status)


    if status == pywraplp.Solver.OPTIMAL or status == pywraplp.Solver.FEASIBLE:
        # for p in data.patients.values():
        #     print("Patient: ", p.id)
        #     for m in data.machines.values():
        #         for d in data.days.values():
        #             for w in getWindowsSet(dataFromFile):
        #                 if t[(p.id, m.id, d.id, w)].solution_value() == 1:
        #                     print(f"Starts on day {d.id}, machine {m.id} and window {w}")
        #                 if x[(p.id, m.id, d.id, w)].solution_value() == 1:
        #                     print(f"Fraction on day {d.id}, machine {m.id} and window {w}")

        print(f'f_1 sum: {sum(f_1[p.id].solution_value() for p in data.patients.values())}')
        print(f'f_2 sum: {sum(f_2[p.id].solution_value() for p in data.patients.values())}')
        print(f'f_3 sum: {sum(f_3[p.id].solution_value() for p in data.patients.values())}')
        print(f'f_4 sum: {sum(f_4[p.id].solution_value() for p in data.patients.values())}')
        print(f'f_5 sum: {sum(f_5[p.id].solution_value() for p in data.patients.values())}')
        print(f'f_6 sum: {sum(f_6[p.id].solution_value() for p in data.patients.values())}')

        print("Cost calculated with solver: ", solver.Objective().Value())
        #print(solver.WallTime())


def warm_start_solver_MIP(assignment):
    model = mip.Model()
    if not model:
        return

    dataFromFile = readFile(args.instance_file)
    data = readData(args.instance_file)

    x = {}
    t = {}
    q = {}
    z = {}
    u = {}
    y = {}
    v = {}
    s = {}
    f_1 = {}
    f_2 = {}
    f_3 = {}
    f_4 = {}
    f_5 = {}
    f_6 = {}
    alpha_1 = 50
    alpha_2 = 100
    alpha_3 = 1
    alpha_4 = 0
    alpha_5 = 10
    alpha_6 = 10

    for p in data.patients.values():
        for m in data.machines.values():
            for d in data.days.values():
                for w in getWindowsSet(dataFromFile):
                    x[(p.id, m.id, d.id, w)] = model.add_var(name=f"x_{p.id}_{m.id}_{d.id}_{w}", var_type=mip.BINARY)
                    t[(p.id, m.id, d.id, w)] = model.add_var(name=f"t_{p.id}_{m.id}_{d.id}_{w}", var_type=mip.BINARY)
                for f in p.getFractions():
                    q[(p.id, m.id, d.id, f)] = model.add_var(name=f"q_{p.id}_{m.id}_{d.id}_{f}", var_type=mip.BINARY)

        f_1[p.id] = model.add_var(name=f"f_1_{p.id}", var_type=mip.INTEGER, lb=0, ub=mip.INF)
        f_2[p.id] = model.add_var(name=f"f_2_{p.id}", var_type=mip.INTEGER, lb=0, ub=mip.INF)
        f_3[p.id] = model.add_var(name=f"f_3_{p.id}", var_type=mip.INTEGER, lb=0, ub=mip.INF)
        f_4[p.id] = model.add_var(name=f"f_4_{p.id}", var_type=mip.INTEGER, lb=0, ub=mip.INF)
        f_5[p.id] = model.add_var(name=f"f_5_{p.id}", var_type=mip.INTEGER, lb=0, ub=mip.INF)
        f_6[p.id] = model.add_var(name=f"f_6_{p.id}", var_type=mip.INTEGER, lb=0, ub=mip.INF)
        for d in data.days.values():
            z[(p.id, d.id)] = model.add_var(name=f"z_{p.id}_{d.id}", var_type=mip.BINARY)
            u[(p.id, d.id)] = model.add_var(name=f"u_{p.id}_{d.id}", var_type=mip.INTEGER, lb=0, ub=getWindowsSet(dataFromFile)[-1])
            for w in getWindowsSet(dataFromFile):
                y[(p.id, d.id, w)] = model.add_var(name=f"y_{p.id}_{d.id}_{w}", var_type=mip.BINARY)
        for f in p.getFractions()[:-1]:
            v[(p.id, f)] = model.add_var(name=f"v_{p.id}_{f}", var_type=mip.BINARY)
            s[(p.id, f)] = model.add_var(name=f"s_{p.id}_{f}", var_type=mip.BINARY)
        v[(p.id, p.getFractions()[-1])] = model.add_var(name=f"v_{p.id}_{p.getFractions()[-1]}", var_type=mip.BINARY)
    

    patient_constr_w = {}
    patient_constr_f = {}
    start_tuple = []
    for (fracNum, patientId), (window, machine, day) in assignment.items():
        patient_constr_w[(patientId, machine, day, window)] = True
        patient_constr_f[(patientId, machine, day, fracNum)] = True
        if fracNum == 0:
            start_tuple.append((t[(patientId, machine, day, window)], 1))
        
        
        start_tuple.append((x[(patientId, machine, day, window)], 1))
        start_tuple.append((q[(patientId, machine, day, fracNum)], 1))

    days_list = list(data.days.values())

    print("Variables Created")

    # Constraints for objective function
    for p in data.patients.values():
        # f_1 
        model.add_constr(sum(q[(p.id, m.id, d.id, 0)] * (d.id - p.minimumDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.minimumDay) == f_1[p.id])
        # f_2 
        model.add_constr(sum(q[(p.id, m.id, d.id, 0)] * (d.id - p.targetDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.targetDay) == f_2[p.id])
        # f_3 
        model.add_constr(sum(z[(p.id, d.id)] for d in data.days.values()) == f_3[p.id])
        # f_4
        model.add_constr(sum(u[(p.id, d.id)] for d in data.days.values()) == f_4[p.id])
        # f_5
        model.add_constr(sum(v[(p.id, f)] for f in p.getFractions()) == f_5[p.id])
        # f_6 "Number of times the machine has been switched to a partialle matched one between fractions"
        model.add_constr(sum(s[(p.id, f)] for f in p.getFractions()[:-1]) == f_6[p.id])

        for m in data.machines.values():
            for d in data.days.values():
                for w in getWindowsSet(dataFromFile):
                    if not patient_constr_w.get((p.id, m.id, d.id, w), False):
                        start_tuple.append((t[(p.id, m.id, d.id, w)], 0))
                        start_tuple.append((x[(p.id, m.id, d.id, w)], 0))
                for f in p.getFractions():
                    if not patient_constr_f.get((p.id, m.id, d.id, f), False):
                        start_tuple.append((q[(p.id, m.id, d.id, f)], 0))

        # Constraints
        fractions = p.getFractionsNumber()
        for matchedMachines in data.allBM:
                for f in range(fractions-1):
                    prev_d = days_list[0]
                    for d in days_list[1:]:
                        # constr 2 "Fractions must be consecutive by days and only on all beam matched machines"
                        model.add_constr(
                            sum(q[(p.id, m.id, prev_d.id, f)] for m in matchedMachines) ==
                            sum(q[(p.id, m.id, d.id, f+1)] for m in matchedMachines)
                        )
                        prev_d = d
        for f in p.getFractions():
            # constr 3 "Fraction f must be scheduled at least and at most once"
            model.add_constr(
                sum(q[(p.id, m.id, d.id, f)] for m in data.machines.values() for d in data.days.values()) == 1
            )

        for m in data.machines.values():
            for d in data.days.values():
                # constr 4 "The first fraction for patient p is scheduled on machine m on day d, in any window,"
                model.add_constr(
                    q[(p.id, m.id, d.id, 0)] == 
                    sum(t[(p.id, m.id, d.id, w)] for w in getWindowsSet(dataFromFile))
                )
                for w in getWindowsSet(dataFromFile):
                    # constr 5 "Correct window w for the first fraction."
                    model.add_constr(
                        t[(p.id, m.id, d.id, w)] <=
                        x[(p.id, m.id, d.id, w)]
                    )
                if (d.id > len(data.days) - p.getFractionsNumber() or d.id < p.minimumDay or d not in p.allowedDays): # Assumo d_min = 0
                    # constr 6
                    model.add_constr(
                        q[(p.id, m.id, d.id, 0)] == 0
                    )
                for f in p.getFractions():
                    if (m not in p.getAllowedMachines() or (f < d.id and (d.id - f) > (len(data.days) - p.getFractionsNumber()))): 
                        # constr 7
                        model.add_constr(
                            q[(p.id, m.id, d.id, f)] == 0
                        )
                model.add_constr(
                    # constr 8
                    sum(x[(p.id, m.id, d.id, w)] for w in getWindowsSet(dataFromFile)) ==
                    sum(q[(p.id, m.id, d.id, f)] for f in p.getFractions())
                )
        
        for ind_d in range(len(days_list)):
            d = days_list[ind_d]
            d_next = days_list[ind_d+1] if ind_d+1 < len(days_list) else None
            # constr 12
            model.add_constr(
                sum(y[(p.id, d.id, w)] for w in getWindowsSet(dataFromFile)) == 1
            )
            for w in getWindowsSet(dataFromFile):
                # constr 11
                model.add_constr(
                    y[(p.id, d.id, w)] >=
                    sum(x[(p.id, m.id, d.id, w)] for m in data.machines.values())
                )
                if d_next != None:
                    # constr 13
                    model.add_constr(
                        z[(p.id, d.id)] >=
                        y[(p.id, d.id, w)] - y[(p.id, d_next.id, w)]
                    )
                    # constr 14
                    model.add_constr(
                        z[(p.id, d.id)] >=
                        y[(p.id, d_next.id, w)] - y[(p.id, d.id, w)]
                    )
            if p.twPref != None:
                # constr 15
                model.add_constr(
                    u[(p.id, d.id)] == 
                    sum(x[(p.id, m.id, d.id, w)] * abs(w - p.twPref) for m in data.machines.values() for w in getWindowsSet(dataFromFile))
                )
            else:
                # constr 16
                model.add_constr(
                    u[(p.id, d.id)] == 0
                )
        for f in range(p.getFractionsNumber()):
            for c_bm in data.completelyBM:
                if f+1 < p.getFractionsNumber():
                    # constr 17
                    model.add_constr(
                        s[(p.id, f)] >=
                        sum(q[(p.id, m.id, d.id, f)] - q[(p.id, m.id, d.id, f+1)] for d in data.days.values() for m in c_bm)
                    )
            # constr 18
            model.add_constr(
                v[(p.id, f)] ==
                sum(q[(p.id, m.id, d.id, f)] for d in data.days.values() for m in data.machines.values() if m not in p.getPreferredMachines())
            )


    for m in data.machines.values():
        for d in data.days.values():
            for w in getWindowsSet(dataFromFile):
                # constr 9
                available = data.timeWindows[f"{d.id}_{m.id}_{w}"].capacity - data.timeWindows[f"{d.id}_{m.id}_{w}"].occupation
                available = available if available >= 0 else 0

                model.add_constr(
                    sum([(x[(p.id, m.id, d.id, w)] - t[(p.id, m.id, d.id, w)]) * p.getFractionDur() + t[(p.id, m.id, d.id, w)] * p.getFirstFractionDur() for p in data.patients.values()]) <= 
                    available
                )

    for treatment in data.treatments.values():
        patients_protocol = [p for p in data.patients.values() if p.treatmentProtocol.id == treatment.id]
        patients_protocol.sort(key=lambda x: x.targetDay)
        for ind_p in range(len(patients_protocol)-1):
            # constr 10
            model.add_constr(
                sum(d.id*sum(q[(patients_protocol[ind_p].id, m.id, d.id, 0)] for m in data.machines.values()) for d in data.days.values()) <=
                sum(d.id*sum(q[(patients_protocol[ind_p+1].id, m.id, d.id, 0)] for m in data.machines.values()) for d in data.days.values())
            )

    print("Constraints Created")

    model.start = start_tuple

    model.objective = mip.minimize(sum(
        [1] +
        [f_1[p.id]*alpha_1 for p in data.patients.values()] +
        [f_2[p.id]*alpha_2 for p in data.patients.values()] +
        [f_3[p.id]*alpha_3 for p in data.patients.values()] +
        [f_4[p.id]*alpha_4 for p in data.patients.values()] +
        [f_5[p.id]*alpha_5 for p in data.patients.values()] +
        [f_6[p.id]*alpha_6 for p in data.patients.values()]
    ))

    # Solve
    model.max_gap = 0.05
    print("Optimizing with MIP library")
    status = model.optimize(max_seconds=300)
    if status == OptimizationStatus.OPTIMAL:
        print('optimal solution cost {} found'.format(model.objective_value))
    elif status == OptimizationStatus.FEASIBLE:
        print('sol.cost {} found, best possible: {}'.format(model.objective_value, model.objective_bound))
    elif status == OptimizationStatus.NO_SOLUTION_FOUND:
        print('no feasible solution found, lower bound is: {}'.format(model.objective_bound))
    if status == OptimizationStatus.OPTIMAL or status == OptimizationStatus.FEASIBLE:
        print('solution:')
        for v in model.vars:
            if abs(v.x) > 1e-6: # only printing non-zeros
                print('{} : {}'.format(v.name, v.x))

def getSolutionToStore(data, assignment, windowsNum):
    solution = {
        'patientAppointments': None,
        'startDays': None
    }
    #  assignment[(fraction, id_patient)] = (best_window, best_machine, best_day, patient.getFractionLength(fraction))
    solution['patientAppointments'] = [[[None, None] for k in range(len(data.patients))] for i in range(len(data.days))]
    solution['startDays'] = [None for k in range(len(data.patients))]
    for (fraction, patientId), (windowId, machineName, dayId, duration) in assignment.items():
        machineId = int(machineName.replace('M', ''))-1
        solution['patientAppointments'][dayId][patientId] = [(machineId*windowsNum)+windowId, duration]
        if fraction == 0:
            solution['startDays'][patientId] = dayId

    return solution

def BestFit(args, alphas):
    dataFromFile = readFile(args.instance_file)
    data = readData(args.instance_file)
    windowSet = getWindowsSet(dataFromFile)

    assignment, heuristic_used, elapsed_time = heuristicBestFit(data, windowSet, args)

    if assignment is not None:
        cost, f_1_tot, f_2_tot, f_3_tot, f_4_tot, f_5_tot, f_6_tot  = calculateCosts(assignment, alphas, data, windowSet, args)
        #f_1_tot_s, f_2_tot_s, f_3_tot_s, f_4_tot_s, f_5_tot_s, f_6_tot_s = verify_with_solver(assignment, alphas, data, windowSet, args)

        #verified = (f_1_tot == f_1_tot_s) and (f_2_tot == f_2_tot_s) and (f_3_tot == f_3_tot_s) and (f_4_tot == f_4_tot_s) and (f_5_tot == f_5_tot_s) and (f_6_tot == f_6_tot_s)

        sol_to_store = getSolutionToStore(data, assignment, dataFromFile['number_windows'])
        import pickle
        with open(f'SimulatedAnnealing/solutions/BestFit/{args.gen}_{args.instance}_obj_{args.obj}.pickle', 'wb') as handle:
            pickle.dump(sol_to_store, handle, protocol=pickle.HIGHEST_PROTOCOL)
    else:
        cost, f_1_tot, f_2_tot, f_3_tot, f_4_tot, f_5_tot, f_6_tot = '-','-','-','-','-','-','-'
        sol_to_store = {}

    csvDict = {
        'obj': args.obj,
        'code': args.gen,
        'instance': args.instance,
        'time to optimum': elapsed_time,
        'objective': cost,
        'f1': f_1_tot,
        'f2': f_2_tot,
        'f3': f_3_tot,
        'f4': f_4_tot,
        'f5': f_5_tot,
        'f6': f_6_tot,
        'seed': args.seed 
    }

    return {'pickle': sol_to_store, 'csv': csvDict}

def FirstFit(args, alphas):
    dataFromFile = readFile(args.instance_file)
    data = readData(args.instance_file)
    windowSet = getWindowsSet(dataFromFile)

    assignment, heuristic_used, elapsed_time = heuristicFirstFit(data, windowSet, args)
    cost, f_1_tot, f_2_tot, f_3_tot, f_4_tot, f_5_tot, f_6_tot  = calculateCosts(assignment, alphas, data, windowSet, args)
    #f_1_tot_s, f_2_tot_s, f_3_tot_s, f_4_tot_s, f_5_tot_s, f_6_tot_s = verify_with_solver(assignment, alphas, data, windowSet, args)

    #verified = (f_1_tot == f_1_tot_s) and (f_2_tot == f_2_tot_s) and (f_3_tot == f_3_tot_s) and (f_4_tot == f_4_tot_s) and (f_5_tot == f_5_tot_s) and (f_6_tot == f_6_tot_s)

    sol_to_store = getSolutionToStore(data, assignment, dataFromFile['number_windows'])

    csvDict = {
        'obj': args.obj,
        'code': args.gen,
        'instance': args.instance,
        'time to optimum': elapsed_time,
        'objective': cost,
        'f1': f_1_tot,
        'f2': f_2_tot,
        'f3': f_3_tot,
        'f4': f_4_tot,
        'f5': f_5_tot,
        'f6': f_6_tot,
        'seed': args.seed 
    }

    return {'pickle': sol_to_store, 'csv': csvDict}