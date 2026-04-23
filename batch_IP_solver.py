import argparse
from ortools.linear_solver import pywraplp
#from readData import readFile, readData, getWindowsSet
from readGeneratedData import readFile, readData, getWindowsSet
import time

def solveBatch(solverId, patientsDaily, alphas, data, windowsSet, costFunctions, sol_to_store, time_limit):
    solver = pywraplp.Solver.CreateSolver(solverId)
    solver.SetTimeLimit(int(1000*time_limit))
    solver.SetNumThreads = 16 
    if not solver:
        return

    # dataFromFile = readFile(args.instance_file)
    # data = readData(args.instance_file)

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
    alpha_1 = alphas['alpha_1']
    alpha_2 = alphas['alpha_2']
    alpha_3 = alphas['alpha_3']
    alpha_4 = alphas['alpha_4']
    alpha_5 = alphas['alpha_5']
    alpha_6 = alphas['alpha_6']

    for p in patientsDaily:
        for m in data.machines.values():
            for d in data.days.values():
                for w in windowsSet:
                    x[(p.id, m.id, d.id, w)] = solver.IntVar(0, 1, f"x_{p.id}_{m.id}_{d.id}_{w}")
                    t[(p.id, m.id, d.id, w)] = solver.IntVar(0, 1, f"t_{p.id}_{m.id}_{d.id}_{w}")
                for f in p.getFractions():
                    q[(p.id, m.id, d.id, f)] = solver.IntVar(0, 1, f"q_{p.id}_{m.id}_{d.id}_{f}")

        f_1[p.id] = solver.IntVar(0, solver.infinity(), f"f_1_{p.id}")
        f_2[p.id] = solver.IntVar(0, solver.infinity(), f"f_2_{p.id}")
        f_3[p.id] = solver.IntVar(0, solver.infinity(), f"f_3_{p.id}")
        f_4[p.id] = solver.IntVar(0, solver.infinity(), f"f_4_{p.id}")
        f_5[p.id] = solver.IntVar(0, solver.infinity(), f"f_5_{p.id}")
        f_6[p.id] = solver.IntVar(0, solver.infinity(), f"f_6_{p.id}")
        for d in data.days.values():
            z[(p.id, d.id)] = solver.IntVar(0, 1, f"z_{p.id}_{d.id}")
            u[(p.id, d.id)] = solver.IntVar(0, windowsSet[-1], f"u_{p.id}_{d.id}")
            for w in windowsSet:
                y[(p.id, d.id, w)] = solver.IntVar(0, 1, f"y_{p.id}_{d.id}_{w}")
        for f in p.getFractions()[:-1]:
            v[(p.id, f)] = solver.IntVar(0, 1, f"v_{p.id}_{f}")
            s[(p.id, f)] = solver.IntVar(0, 1, f"s_{p.id}_{f}")
        v[(p.id, p.getFractions()[-1])] = solver.IntVar(0, 1, f"v_{p.id}_{p.getFractions()[-1]}")
    



    # Constraints for objective function
    for p in patientsDaily:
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
    days_list = list(data.days.values())

    for p in patientsDaily:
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
                    sum(t[(p.id, m.id, d.id, w)] for w in windowsSet)
                )
                for w in windowsSet:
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
                    sum(x[(p.id, m.id, d.id, w)] for w in windowsSet) ==
                    sum(q[(p.id, m.id, d.id, f)] for f in p.getFractions())
                )
        
        for ind_d in range(len(days_list)):
            d = days_list[ind_d]
            d_next = days_list[ind_d+1] if ind_d+1 < len(days_list) else None
            # constr 12
            solver.Add(
                sum(y[(p.id, d.id, w)] for w in windowsSet) == 1
            )
            for w in windowsSet:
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
                    sum(x[(p.id, m.id, d.id, w)] * abs(w - p.twPref) for m in data.machines.values() for w in windowsSet)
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
            for w in windowsSet:
                # constr 9
                available = data.timeWindows[f"{d.id}_{m.id}_{w}"].capacity - data.timeWindows[f"{d.id}_{m.id}_{w}"].occupation
                available = available if available >= 0 else 0

                solver.Add(
                    sum([(x[(p.id, m.id, d.id, w)] - t[(p.id, m.id, d.id, w)]) * p.getFractionDur() + t[(p.id, m.id, d.id, w)] * p.getFirstFractionDur() for p in patientsDaily]) <= 
                    available
                )

    for treatment in data.treatments.values():
        patients_protocol = [p for p in patientsDaily if p.treatmentProtocol.id == treatment.id]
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
            [f_1[p.id]*alpha_1 for p in patientsDaily] +
            [f_2[p.id]*alpha_2 for p in patientsDaily] +
            [f_3[p.id]*alpha_3 for p in patientsDaily] +
            [f_4[p.id]*alpha_4 for p in patientsDaily] +
            [f_5[p.id]*alpha_5 for p in patientsDaily] +
            [f_6[p.id]*alpha_6 for p in patientsDaily]
        )
    )

    # Objective: minimize the number of days used
    print(f"Solving with {solver.SolverVersion()}")
    # solver.EnableOutput()
    status = solver.Solve()
    print('Time in milliseconds:', solver.WallTime())
    if status == pywraplp.Solver.OPTIMAL:
        print("solved")
    elif status == pywraplp.Solver.FEASIBLE:
        print('feasible')
    elif status == pywraplp.Solver.INFEASIBLE:
        print('infeasible')
    elif status == pywraplp.Solver.UNBOUNDED:
        print('unbounded')
    elif status == pywraplp.Solver.ABNORMAL:
        print('abnormal')
    elif status == pywraplp.Solver.NOT_SOLVED:
        print('not solved')
    else:
        print('Status', status)


    if status == pywraplp.Solver.OPTIMAL or status == pywraplp.Solver.FEASIBLE:
        for p in patientsDaily:
            for m in data.machines.values():
                for d in data.days.values():
                    for w in windowsSet:
                        if x[(p.id, m.id, d.id, w)].solution_value() == 1:
                            for f in p.getFractions():
                                if q[(p.id, m.id, d.id, f)].solution_value() == 1:
                                    data.timeWindows[f"{d.id}_{m.id}_{w}"].updateOccupation(p.getFractionLength(f))
                                    sol_to_store[(p.id, m.id, d.id, w)] = f

            costFunctions['f_1'][p.id] = f_1[p.id].solution_value()
            costFunctions['f_2'][p.id] = f_2[p.id].solution_value()
            costFunctions['f_3'][p.id] = f_3[p.id].solution_value()
            costFunctions['f_4'][p.id] = f_4[p.id].solution_value()
            costFunctions['f_5'][p.id] = f_5[p.id].solution_value()
            costFunctions['f_6'][p.id] = f_6[p.id].solution_value()

        print(f'f_1 sum: {sum(costFunctions["f_1"][p.id] for p in patientsDaily)}')
        print(f'f_2 sum: {sum(costFunctions["f_2"][p.id] for p in patientsDaily)}')
        print(f'f_3 sum: {sum(costFunctions["f_3"][p.id] for p in patientsDaily)}')
        print(f'f_4 sum: {sum(costFunctions["f_4"][p.id] for p in patientsDaily)}')
        print(f'f_5 sum: {sum(costFunctions["f_5"][p.id] for p in patientsDaily)}')
        print(f'f_6 sum: {sum(costFunctions["f_6"][p.id] for p in patientsDaily)}')
        print('---------------------')
        print('Objective: ', solver.Objective().Value())
        print('Time:', solver.WallTime())
        print('---------------------')

        return data, costFunctions, sol_to_store, status
    
    return None, None, None, status

def solve(solverId, args, alphas):
    costFunctions = {
        'f_1': {},
        'f_2': {},
        'f_3': {},
        'f_4': {},
        'f_5': {},
        'f_6': {}
    }
    dataFromFile = readFile(args.instance_file)
    data = readData(args.instance_file)
    sol_to_store = {}
    daysList = list(data.days.values())
    patientsList = list(data.patients.values())
    patientsBatch = [[patient for patient in patientsList if patient.minimumDay == day.id] for day in daysList]
    patientsBatch = list(filter(None, patientsBatch))
    count = 0
    feasibility = True
    time_pieces = (args.time_limit * 3 / 4) / (len(patientsList) - len(patientsBatch[0]))
    start_time = time.time()

    for ind_pd, patientsDaily in enumerate(patientsBatch):
        if ind_pd == 0:
            time_limit = args.time_limit / 4
        else:
            time_limit = time_pieces * len(patientsDaily)
        print('time batch', time_limit)
        count += len(patientsDaily)
        print(f"{count} out of {len(patientsList)} patients")
        data, costFunctions, sol_to_store, status = solveBatch(solverId, patientsDaily, alphas[args.obj], data, getWindowsSet(dataFromFile), costFunctions, sol_to_store, time_limit)
        if status != pywraplp.Solver.OPTIMAL and status != pywraplp.Solver.FEASIBLE:
            feasibility = False
            break
        if (time.time() - start_time) > args.time_limit:
            feasibility = False
            break
    
    elapsed_time = ((time.time() - start_time))
    
    if feasibility:
        f_1_tot = sum([costFunctions['f_1'][p.id] for p in data.patients.values()])
        f_2_tot = sum([costFunctions['f_2'][p.id] for p in data.patients.values()])
        f_3_tot = sum([costFunctions['f_3'][p.id] for p in data.patients.values()])
        f_4_tot = sum([costFunctions['f_4'][p.id] for p in data.patients.values()])
        f_5_tot = sum([costFunctions['f_5'][p.id] for p in data.patients.values()])
        f_6_tot = sum([costFunctions['f_6'][p.id] for p in data.patients.values()])

        objective_val = (
            1 + 
            f_1_tot*alphas[args.obj]['alpha_1'] +
            f_2_tot*alphas[args.obj]['alpha_2'] +
            f_3_tot*alphas[args.obj]['alpha_3'] +
            f_4_tot*alphas[args.obj]['alpha_4'] +
            f_5_tot*alphas[args.obj]['alpha_5'] +
            f_6_tot*alphas[args.obj]['alpha_6']
        )

        csvDict = {
            'obj': args.obj,
            'code': args.gen,
            'instance': args.instance,
            'time to optimum': elapsed_time,
            'time to feasible':  0,
            'objective': objective_val,
            'solver status': 'Feasible',
            'f1': f_1_tot,
            'f2': f_2_tot,
            'f3': f_3_tot,
            'f4': f_4_tot,
            'f5': f_5_tot,
            'f6': f_6_tot,
            'seed': args.seed 
        }
    
    else:
        sol_to_store = None
        csvDict = {
            'obj': args.obj,
            'code': args.gen,
            'instance': args.instance,
            'time to optimum': '---',
            'time to feasible': '---',
            'objective': '---',
            'solver status': 'Not Feasible',
            'f1': '---',
            'f2': '---',
            'f3': '---',
            'f4': '---',
            'f5': '---',
            'f6': '---',
            'seed': args.seed 
        }

    return {'pickle': sol_to_store, 'csv': csvDict}

def solveCPLEX(args, alphas):
    solverId = 'CPLEX_MIP'
    return solve(solverId, args, alphas)

def solveSAT(args, alphas):
    solverId = 'SAT'
    return solve(solverId, args, alphas)