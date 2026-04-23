import argparse
import pickle
from ortools.linear_solver import pywraplp
#from readData import readFile, readData, getWindowsSet
from readGeneratedData import readFile, readData, getWindowsSet
import time


def solve(args, alphas, solver='CPLEX_MIP'):
    solver = pywraplp.Solver.CreateSolver(solver)
    solver.SetTimeLimit(args.time_limit)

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
                for w in getWindowsSet(dataFromFile):
                    x[(p.id, m.id, d.id, w)] = solver.IntVar(0, 1, f"x_{p.id}_{m.id}_{d.id}_{w}")
                    t[(p.id, m.id, d.id, w)] = solver.IntVar(0, 1, f"t_{p.id}_{m.id}_{d.id}_{w}")
                for f in p.getFractions():
                    q[(p.id, m.id, d.id, f)] = solver.IntVar(0, 1, f"q_{p.id}_{m.id}_{d.id}_{f}")

    for p in data.patients.values():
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
    days_list = list(data.days.values())

    for p in data.patients.values():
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
                # constr 9
                available = data.timeWindows[f"{d.id}_{m.id}_{w}"].capacity - data.timeWindows[f"{d.id}_{m.id}_{w}"].occupation
                available = available if available >= 0 else 0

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
        status_str = "Optimal"
    elif status == pywraplp.Solver.FEASIBLE:
        status_str = 'Feasible'
    elif status == pywraplp.Solver.INFEASIBLE:
        status_str = 'Infeasible'
    elif status == pywraplp.Solver.UNBOUNDED:
        status_str = 'Unbounded'
    elif status == pywraplp.Solver.ABNORMAL:
        status_str = 'Abnormal'
    elif status == pywraplp.Solver.MODEL_INVALID:
        status_str = 'Model invalid'
    elif status == pywraplp.Solver.NOT_SOLVED:
        status_str = 'Not solved'
    else:
        status_str = f"Status is: {status}"
    
    print(status_str)


    if status == pywraplp.Solver.OPTIMAL or status == pywraplp.Solver.FEASIBLE:
        f_1_tot = sum(f_1[p.id].solution_value() for p in data.patients.values())
        print(f'f_1 sum: {f_1_tot}')
        f_2_tot = sum(f_2[p.id].solution_value() for p in data.patients.values())
        print(f'f_2 sum: {f_2_tot}')
        f_3_tot = sum(f_3[p.id].solution_value() for p in data.patients.values())
        print(f'f_3 sum: {f_3_tot}')
        f_4_tot = sum(f_4[p.id].solution_value() for p in data.patients.values())
        print(f'f_4 sum: {f_4_tot}')
        f_5_tot = sum(f_5[p.id].solution_value() for p in data.patients.values())
        print(f'f_5 sum: {f_5_tot}')
        f_6_tot = sum(f_6[p.id].solution_value() for p in data.patients.values())
        print(f'f_6 sum: {f_6_tot}')
        print(solver.Objective().Value())
        print(solver.WallTime())

        # for p in data.patients.values():
        #     print(f'Patient {p.id}')
        #     for m in data.machines.values():
        #         for d in data.days.values():
        #             for w in getWindowsSet(dataFromFile):
        #                 if x[(p.id, m.id, d.id, w)].solution_value() == 1:
        #                     print(f'Machine {m.id}, Day {d.id}, Window {w}')
        #                     for f in p.getFractions():
        #                         if q[(p.id, m.id, d.id, f)].solution_value() == 1:
        #                             print(f'Fraction {f}')
        sol_to_store = {}
        for p in data.patients.values():
            for m in data.machines.values():
                for d in data.days.values():
                    for w in getWindowsSet(dataFromFile):
                        if x[(p.id, m.id, d.id, w)].solution_value() == 1:
                            for f in p.getFractions():
                                if q[(p.id, m.id, d.id, f)].solution_value() == 1:
                                    sol_to_store[(p.id, m.id, d.id, w)] = f
        csvDict = {
            'obj': args.obj,
            'code': args.gen,
            'instance': args.instance,
            'time to optimum': solver.WallTime(),
            'time to feasible':  0,
            'objective': solver.Objective().Value(),
            'solver status': status_str,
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
            'solver status': status_str,
            'f1': '---',
            'f2': '---',
            'f3': '---',
            'f4': '---',
            'f5': '---',
            'f6': '---',
            'seed': args.seed 
        }
    return {'pickle': sol_to_store, 'csv': csvDict}