import argparse
from ortools.linear_solver import pywraplp
#from readData import readFile, readData, getWindowsSet
from readGeneratedData import readFile, readData, getWindowsSet
import random
import copy
import time

def generateSchedules(schedulesNumber, args):
    dataFromFile = readFile(args.instance_file)
    data = readData(args.instance_file)
    
    x = [{} for _ in range(schedulesNumber)]
    t = [{} for _ in range(schedulesNumber)]
    q = [{} for _ in range(schedulesNumber)]
    y = [{} for _ in range(schedulesNumber)]
    z = [{} for _ in range(schedulesNumber)]
    u = [{} for _ in range(schedulesNumber)]
    v = [{} for _ in range(schedulesNumber)]
    s = [{} for _ in range(schedulesNumber)]

    for k in range(schedulesNumber):
        timeWindows = copy.deepcopy(data.timeWindows)
        daysList = list(data.days.values())
        treatmentsList = list(data.treatments.values())
        random.shuffle(treatmentsList)
        for treatment in data.treatments.values():
            patients_protocol = [p for p in data.patients.values() if p.treatmentProtocol.id == treatment.id]
            patients_protocol.sort(key=lambda x: x.targetDay)
            previousPatientStartDay = 0
            for p in patients_protocol:
                skipFirstSchedule = random.random() > 0.5
                machinesList = p.getAllowedMachines()
                random.shuffle(machinesList)
                m = machinesList[0]
                scheduleFound = False
                windowsList = getWindowsSet(dataFromFile)
                i = 0
                j = 0
                while not scheduleFound and i + p.getFractionsNumber() < len(daysList):
                    if (i < p.minimumDay or i not in p.getAllowedDaysIndexes()):# or i < previousPatientStartDay):
                        i += 1
                        continue

                    w = random.choice(windowsList)
                    while j < p.getFractionsNumber() and timeWindows[f"{daysList[i+j].id}_{m.id}_{w}"].getAvailableMinutes() - p.getFractionLength(j) >= 0:
                        j += 1
                    if j != p.getFractionsNumber():
                        j = 0
                        i += 1
                    elif skipFirstSchedule:
                        j = 0
                        i += 1
                        skipFirstSchedule = False
                    else:
                        scheduleFound = True
                        previousPatientStartDay = i

                if not scheduleFound:
                    raise Exception("Schedule not found")
                
                for j in p.getFractions(): # w and m should remain the chosen ones
                    x[k][(p.id, m.id, daysList[i+j].id, w)] = 1
                    if j == 0:
                        t[k][(p.id, m.id, daysList[i+j].id, w)] = 1
                    q[k][(p.id, m.id, daysList[i+j].id, j)] = 1

                    # update schedule
                    timeWindows[f"{daysList[i+j].id}_{m.id}_{w}"].updateOccupation(p.getFractionLength(j))

                    # y = 1 if patient p is scheduled on day d in time window w
                    y[k][(p.id, daysList[i+j].id, w)] = 1
                    # z = 1 if patient p has switched windows from day d to d+1
                    z[k][(p.id, daysList[i+j].id)] = 0 # the window is always the same for all days
                    # u = timeWindow preference violation for patient p on day d ("distance" from preferred time window)
                    u[k][(p.id, daysList[i+j].id)] = abs(w - p.getPreferredTimeWindow()) if p.getPreferredTimeWindow() != None else 0
                    # v = 1 if patient p is scheduled on non preferred machine on fraction j
                    v[k][(p.id, j)] = 1 if m not in p.getPreferredMachines() else 0
                    # 1 if patient p switches to a partially beam-matched machine from fraction j to j+1
                    s[k][(p.id, j)] = 0 # machine is always the same for all days

    return {p.id: [i for i in range(schedulesNumber)] for p in data.patients.values()}, x, t, q, z, u, v, s

def solveSubProblem(args, p, alphas,  c_lambda, c_gamma, c_eta, c_eta_prev, timeLimit):
    solver = pywraplp.Solver.CreateSolver('CPLEX_MIP')
    solver.SetTimeLimit(int(timeLimit*1000))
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
    c = {}


    for m in data.machines.values():
        for d in data.days.values():
            for w in getWindowsSet(dataFromFile):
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
    c[p.id] = solver.IntVar(0, solver.infinity(), f"c_{p.id}")

    for d in data.days.values():
        z[(p.id, d.id)] = solver.IntVar(0, 1, f"z_{p.id}_{d.id}")
        u[(p.id, d.id)] = solver.IntVar(0, getWindowsSet(dataFromFile)[-1], f"u_{p.id}_{d.id}")
        for w in getWindowsSet(dataFromFile):
            y[(p.id, d.id, w)] = solver.IntVar(0, 1, f"y_{p.id}_{d.id}_{w}")
    for f in p.getFractions()[:-1]:
        v[(p.id, f)] = solver.IntVar(0, 1, f"v_{p.id}_{f}")
        s[(p.id, f)] = solver.IntVar(0, 1, f"s_{p.id}_{f}")
    v[(p.id, p.getFractions()[-1])] = solver.IntVar(0, 1, f"v_{p.id}_{p.getFractions()[-1]}")
    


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

    solver.Add(
        sum([
            alphas[args.obj]['alpha_1']*f_1[p.id],
            alphas[args.obj]['alpha_2']*f_2[p.id],
            alphas[args.obj]['alpha_3']*f_3[p.id], 
            alphas[args.obj]['alpha_4']*f_4[p.id], 
            alphas[args.obj]['alpha_5']*f_5[p.id], 
            alphas[args.obj]['alpha_6']*f_6[p.id]
        ]) == c[p.id]
    )

    # Constraints
    days_list = list(data.days.values())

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
                # constr 32
                available = data.timeWindows[f"{d.id}_{m.id}_{w}"].capacity - data.timeWindows[f"{d.id}_{m.id}_{w}"].occupation
                available = available if available >= 0 else 0

                solver.Add(
                    (x[(p.id, m.id, d.id, w)] - t[(p.id, m.id, d.id, w)]) * p.getFractionDur() + t[(p.id, m.id, d.id, w)] * p.getFirstFractionDur() <= 
                    available
                )


    solver.Minimize(
        solver.Sum(
            [
                c[p.id], 
                -c_lambda,  
                -sum(
                    c_gamma[(m.id, d.id, w)] * 
                    (
                        (x[(p.id, m.id, d.id, w)] - t[(p.id, m.id, d.id, w)]) * p.getFractionDur() 
                        + t[(p.id, m.id, d.id, w)] * p.getFirstFractionDur()
                    ) for m in data.machines.values() for d in data.days.values() for w in getWindowsSet(dataFromFile)
                ),
                -(c_eta_prev - c_eta)*sum(t[(p.id, m.id, d.id, w)]*d.id for m in data.machines.values() for d in data.days.values() for w in getWindowsSet(dataFromFile))
            ]
        )
    )
    
    # print(f"Solving with {solver.SolverVersion()}")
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

    solutions = {
        'x': {},
        't': {},
        'q': {},
        'z': {},
        'u': {},
        'v': {},
        's': {},
    }    
    if status == pywraplp.Solver.OPTIMAL or status == pywraplp.Solver.FEASIBLE:
        for m in data.machines.values():
            for d in data.days.values():
                for w in getWindowsSet(dataFromFile):
                    solutions['x'][(p.id, m.id, d.id, w)] = x[(p.id, m.id, d.id, w)].solution_value()
                    solutions['t'][(p.id, m.id, d.id, w)] = t[(p.id, m.id, d.id, w)].solution_value()
                for f in p.getFractions():
                    solutions['q'][(p.id, m.id, d.id, f)] = q[(p.id, m.id, d.id, f)].solution_value()
        for d in data.days.values():
            solutions['z'][(p.id, d.id)] = z[(p.id, d.id)].solution_value()
            solutions['u'][(p.id, d.id)] = u[(p.id, d.id)].solution_value()
        for f in p.getFractions()[:-1]:
            solutions['v'][(p.id, f)] = v[(p.id, f)].solution_value()
            solutions['s'][(p.id, f)] = s[(p.id, f)].solution_value()
        solutions['v'][(p.id, p.getFractions()[-1])] = v[(p.id, p.getFractions()[-1])].solution_value()

        #print(solver.Objective().Value())
        #print(solver.WallTime())

        return solutions['x'], solutions['t'], solutions['q'], solutions['z'], solutions['u'], solutions['v'], solutions['s'], solver.Objective().Value()
    else:
        return None 

def initializeMasterProblem(solver, args, alphas, schedules, x, t, q, z, u, v, s, relaxed = True):
    dataFromFile = readFile(args.instance_file)
    data = readData(args.instance_file)

    f_1 = {}
    f_2 = {}
    f_3 = {}
    f_4 = {}
    f_5 = {}
    f_6 = {}
    c = {}
    a = {}

    constraints = {'c_lambda': {}, 'c_gamma': {}, 'c_eta': {}}
    c_lambda = {}
    c_gamma = {}
    c_eta = {}

    for p in data.patients.values():
        for i in schedules[p.id]: 
            # f_1[(p.id, i)] = solver.IntVar(0, solver.infinity(), f"f_1_{p.id}_{i}")
            # f_2[(p.id, i)] = solver.IntVar(0, solver.infinity(), f"f_2_{p.id}_{i}")
            # f_3[(p.id, i)] = solver.IntVar(0, solver.infinity(), f"f_3_{p.id}_{i}")
            # f_4[(p.id, i)] = solver.IntVar(0, solver.infinity(), f"f_4_{p.id}_{i}")
            # f_5[(p.id, i)] = solver.IntVar(0, solver.infinity(), f"f_5_{p.id}_{i}")
            # f_6[(p.id, i)] = solver.IntVar(0, solver.infinity(), f"f_6_{p.id}_{i}")

            # c[(p.id, i)] = solver.IntVar(0, solver.infinity(), f"c_{p.id}_{i}")
            if relaxed:
                a[(p.id, i)] = solver.NumVar(0, 1, f"a_{p.id}_{i}")
            else:
                a[(p.id, i)] = solver.IntVar(0, 1, f"a_{p.id}_{i}")

            # Constraints for objective function
            # f_1 
            f_1[(p.id, i)] = sum(q[i].get((p.id, m.id, d.id, 0), 0) * (d.id - p.minimumDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.minimumDay)
            # f_2 
            f_2[(p.id, i)] = sum(q[i].get((p.id, m.id, d.id, 0), 0) * (d.id - p.targetDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.targetDay)
            # f_3 
            f_3[(p.id, i)] = sum(z[i].get((p.id, d.id), 0) for d in data.days.values())
            # f_4
            f_4[(p.id, i)] = sum(u[i].get((p.id, d.id), 0) for d in data.days.values())
            # f_5
            f_5[(p.id, i)] = sum(v[i].get((p.id, f), 0) for f in p.getFractions())
            # f_6 "Number of times the machine has been switched to a partialle matched one between fractions"
            f_6[(p.id, i)] = sum(s[i].get((p.id, f), 0) for f in p.getFractions()[:-1])

            c[(p.id, i)] = sum([
                alphas[args.obj]['alpha_1']*f_1[(p.id, i)],
                alphas[args.obj]['alpha_2']*f_2[(p.id, i)],
                alphas[args.obj]['alpha_3']*f_3[(p.id, i)], 
                alphas[args.obj]['alpha_4']*f_4[(p.id, i)], 
                alphas[args.obj]['alpha_5']*f_5[(p.id, i)], 
                alphas[args.obj]['alpha_6']*f_6[(p.id, i)]
            ])

        # Constr 27
        constraints['c_lambda'][p.id] = solver.Add(
            sum(a[(p.id, i)] for i in schedules[p.id]) == 1
        )

    for m in data.machines.values():
        for d in data.days.values():
            for w in getWindowsSet(dataFromFile):
                # constr 28
                available = data.timeWindows[f"{d.id}_{m.id}_{w}"].capacity - data.timeWindows[f"{d.id}_{m.id}_{w}"].occupation
                available = available if available >= 0 else 0

                constraints['c_gamma'][(m.id, d.id, w)] = solver.Add(
                    sum(a[(p.id, i)]*((x[i].get((p.id, m.id, d.id, w), 0) - t[i].get((p.id, m.id, d.id, w), 0)) * p.getFractionDur() + t[i].get((p.id, m.id, d.id, w), 0) * p.getFirstFractionDur()) for p in data.patients.values() for i in schedules[p.id]) <=
                    available
                )

    for treatment in data.treatments.values():
        patients_protocol = [p for p in data.patients.values() if p.treatmentProtocol.id == treatment.id]
        patients_protocol.sort(key=lambda x: x.targetDay)
        for ind_p in range(len(patients_protocol)-1):
            # constr 29
            constraints['c_eta'][(treatment.id, patients_protocol[ind_p].id)] = solver.Add(
                sum(a[(patients_protocol[ind_p].id, i)]*sum(d.id*sum(t[i].get((patients_protocol[ind_p].id, m.id, d.id, w), 0) for m in data.machines.values() for w in getWindowsSet(dataFromFile)) for d in data.days.values()) for i in schedules[patients_protocol[ind_p].id]) <=
                sum(a[(patients_protocol[ind_p+1].id, i)]*sum(d.id*sum(t[i].get((patients_protocol[ind_p+1].id, m.id, d.id, w), 0) for m in data.machines.values() for w in getWindowsSet(dataFromFile)) for d in data.days.values()) for i in schedules[patients_protocol[ind_p+1].id])
            )

    solver.Minimize(
        solver.Sum(
            [1] +
            [c[(p.id, i)]*a[(p.id, i)] for p in data.patients.values() for i in schedules[p.id]]
        )
    )

    c_lambda, c_gamma, c_eta, status_str, obj = solveMasterProblem(solver, data, dataFromFile, constraints, relaxed)

    return c_lambda, c_gamma, c_eta, constraints, a, status_str, obj
    
def addColumnPrimal(solverMaster, args, constraints, scheduleNum, alphas, x, t, q, z, u, v, s, a):
    data = readData(args.instance_file)
    dataFromFile = readFile(args.instance_file)
    
    objective = solverMaster.Objective() 

    for p in data.patients.values():
        # f_1 = solverMaster.IntVar(0, solverMaster.infinity(), f"f_1_{p.id}_{scheduleNum}")
        # f_2 = solverMaster.IntVar(0, solverMaster.infinity(), f"f_2_{p.id}_{scheduleNum}")
        # f_3 = solverMaster.IntVar(0, solverMaster.infinity(), f"f_3_{p.id}_{scheduleNum}")
        # f_4 = solverMaster.IntVar(0, solverMaster.infinity(), f"f_4_{p.id}_{scheduleNum}")
        # f_5 = solverMaster.IntVar(0, solverMaster.infinity(), f"f_5_{p.id}_{scheduleNum}")
        # f_6 = solverMaster.IntVar(0, solverMaster.infinity(), f"f_6_{p.id}_{scheduleNum}")

        # c = solverMaster.IntVar(0, solverMaster.infinity(), f"c_{p.id}_{scheduleNum}")
        a[(p.id, scheduleNum)] = solverMaster.NumVar(0, 1, f"a_{p.id}_{scheduleNum}")

        # Constraints for objective function
        # f_1 
        f_1 = sum(q[scheduleNum].get((p.id, m.id, d.id, 0), 0) * (d.id - p.minimumDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.minimumDay)
        # f_2 
        f_2 = sum(q[scheduleNum].get((p.id, m.id, d.id, 0), 0) * (d.id - p.targetDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.targetDay)
        # f_3 
        f_3 = sum(z[scheduleNum].get((p.id, d.id), 0) for d in data.days.values())
        # f_4
        f_4 = sum(u[scheduleNum].get((p.id, d.id), 0) for d in data.days.values())
        # f_5
        f_5 = sum(v[scheduleNum].get((p.id, f), 0) for f in p.getFractions())
        # f_6 "Number of times the machine has been switched to a partialle matched one between fractions"
        f_6 = sum(s[scheduleNum].get((p.id, f), 0) for f in p.getFractions()[:-1])

        c = sum([
            alphas[args.obj]['alpha_1']*f_1,
            alphas[args.obj]['alpha_2']*f_2,
            alphas[args.obj]['alpha_3']*f_3, 
            alphas[args.obj]['alpha_4']*f_4, 
            alphas[args.obj]['alpha_5']*f_5, 
            alphas[args.obj]['alpha_6']*f_6
        ])

        objective.SetCoefficient(a[(p.id, scheduleNum)], c)

        # constr 27
        constraints['c_lambda'][p.id].SetCoefficient(a[(p.id, scheduleNum)], 1)
        
        # constr 28
        for m in data.machines.values():
            for d in data.days.values():
                for w in getWindowsSet(dataFromFile):
                    # constr 28
                    available = data.timeWindows[f"{d.id}_{m.id}_{w}"].capacity - data.timeWindows[f"{d.id}_{m.id}_{w}"].occupation
                    available = available if available >= 0 else 0
                    constraints['c_gamma'][(m.id, d.id, w)].SetCoefficient(a[(p.id, scheduleNum)], ((x[scheduleNum].get((p.id, m.id, d.id, w), 0) - t[scheduleNum].get((p.id, m.id, d.id, w), 0)) * p.getFractionDur() + t[scheduleNum].get((p.id, m.id, d.id, w), 0) * p.getFirstFractionDur()))

    for treatment in data.treatments.values():
        patients_protocol = [p for p in data.patients.values() if p.treatmentProtocol.id == treatment.id]
        patients_protocol.sort(key=lambda x: x.targetDay)
        for ind_p in range(len(patients_protocol)-1):
            # constr 29
            constraints['c_eta'][(treatment.id, patients_protocol[ind_p].id)].SetCoefficient(a[(patients_protocol[ind_p].id, scheduleNum)], sum(d.id*sum(t[scheduleNum].get((patients_protocol[ind_p].id, m.id, d.id, w), 0) for m in data.machines.values() for w in getWindowsSet(dataFromFile)) for d in data.days.values()))

            constraints['c_eta'][(treatment.id, patients_protocol[ind_p].id)].SetCoefficient(a[(patients_protocol[ind_p+1].id, scheduleNum)], sum(d.id*sum(t[scheduleNum].get((patients_protocol[ind_p+1].id, m.id, d.id, w), 0) for m in data.machines.values() for w in getWindowsSet(dataFromFile)) for d in data.days.values()))
    
    c_lambda, c_gamma, c_eta, status_str, obj = solveMasterProblem(solverMaster, data, dataFromFile, constraints)

    return c_lambda, c_gamma, c_eta, constraints, a, status_str, obj
    
def solveMasterProblem(solverMaster, data, dataFromFile, constraints, relaxed = True):
    print(f"Solving with {solverMaster.SolverVersion()}")
    # solver.EnableOutput()
    status = solverMaster.Solve()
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
        c_lambda = {}
        c_gamma = {}
        c_eta = {}
        if relaxed:
            for m in data.machines.values():
                for d in data.days.values():
                    for w in getWindowsSet(dataFromFile):
                        c_gamma[(m.id, d.id, w)] = constraints['c_gamma'][(m.id, d.id, w)].dual_value()

            for p in data.patients.values():
                c_lambda[p.id] = constraints['c_lambda'][p.id].dual_value()

            for treatment in data.treatments.values():
                patients_protocol = [p for p in data.patients.values() if p.treatmentProtocol.id == treatment.id]
                patients_protocol.sort(key=lambda x: x.targetDay)
                for ind_p in range(len(patients_protocol)-1):
                    c_eta[(treatment.id, patients_protocol[ind_p].id)] = constraints['c_eta'][(treatment.id, patients_protocol[ind_p].id)].dual_value()

        print(solverMaster.WallTime())
        print(f'Objective value: {solverMaster.Objective().Value()}')

        return c_lambda, c_gamma, c_eta, status_str, solverMaster.Objective().Value()
    else:
        return None, None, None, status_str, None

def getPrevOfKey(myDict, key):
    keys_list = list(myDict.keys())
    
    key_index = keys_list.index(key)

    # Check if there's a previous element
    if key_index > 0:
        # Get the previous key
        prev_key = keys_list[key_index - 1]
        # Get the value of the previous key
        return myDict[prev_key]
    else:
        return 0

def solve(args, alphas):
    random.seed(args.seed)
    
    solverMaster = pywraplp.Solver.CreateSolver('CPLEX_LP')
    solverMaster.SetTimeLimit(args.time_limit*1000)

    schedulesNumber = 75

    schedules, x, t, q, z, u, v, s = generateSchedules(schedulesNumber, args)

    print("Schedule Generated")

    # Capture the time before solving
    start_time = time.time()
    c_lambda, c_gamma, c_eta, constraints, a, status_str, obj = initializeMasterProblem(solverMaster, args, alphas, schedules, x, t, q, z, u, v, s)
    

    i = schedulesNumber
    negativeReducedCosts = True
    elapsed_time = time.time() - start_time
    solvedMIP = False
    
    print("Master problem initialized, elapsed time: ", elapsed_time)

    while negativeReducedCosts and elapsed_time < args.time_limit:
        print(f'iteration: {i}')
        x.append({})
        t.append({})
        q.append({})
        z.append({})
        u.append({})
        v.append({})
        s.append({})

        negativeReducedCosts = False
        for p in readData(args.instance_file).patients.values():
            elapsed_time = (time.time() - start_time)
            if elapsed_time >= args.time_limit:
                print("During sub problem, the time limit has been reached")
                #schedules[p.id].remove(i)
                break
            
            lambda_p = c_lambda[p.id]
            eta_p = c_eta.get((p.treatmentProtocol.id, p.id), 0)
            eta_prev = getPrevOfKey(c_eta, (p.treatmentProtocol.id, p.id)) if c_eta.get((p.treatmentProtocol.id, p.id)) != None else 0
            
            timeLimit = args.time_limit - elapsed_time
            #should I modify the overall schedule in some way to get feasible patient schedule?
            subResult = solveSubProblem(args, p, alphas, lambda_p, c_gamma, eta_p, eta_prev, timeLimit)

            if subResult is None:
                print("Sub problem was not feasible")
                continue
            else:
                x_p = subResult[0] 
                t_p = subResult[1]
                q_p = subResult[2]
                z_p = subResult[3]
                u_p = subResult[4]
                v_p = subResult[5]
                s_p = subResult[6]
                obj_val = subResult[7]

            if obj_val < -1e-4:
                print(p.id, obj_val)
                negativeReducedCosts = True

            schedules[p.id].append(i)
            x[i].update(x_p)
            t[i].update(t_p)
            q[i].update(q_p)
            z[i].update(z_p)
            u[i].update(u_p)
            v[i].update(v_p)
            s[i].update(s_p)

        elapsed_time = (time.time() - start_time)
        if (negativeReducedCosts and elapsed_time < args.time_limit):
            #solverMaster.SetTimeLimit(solverMaster.WallTime()+args.time_limit*1000)
            c_lambda, c_gamma, c_eta, constraints, a, status_str, obj = addColumnPrimal(solverMaster, args, constraints, i, alphas, x, t, q, z, u, v, s, a)
            i += 1
            elapsed_time = (time.time() - start_time)
        else:
            #solve with mip
            print("Solving with MIP cause time limit exceeded")
            solverMasterMIP = pywraplp.Solver.CreateSolver('CPLEX_MIP')
            c_lambda, c_gamma, c_eta, constraints, a, status_str, obj = initializeMasterProblem(solverMasterMIP, args, alphas, schedules, x, t, q, z, u, v, s, False)
            elapsed_time = (time.time() - start_time)
            solvedMIP = True
            break

    if not solvedMIP:
        print("Solving with MIP")
        solverMasterMIP = pywraplp.Solver.CreateSolver('CPLEX_MIP')
        c_lambda, c_gamma, c_eta, constraints, a, status_str, obj = initializeMasterProblem(solverMasterMIP, args, alphas, schedules, x, t, q, z, u, v, s, False)
        elapsed_time = (time.time() - start_time)

    
    if status_str == "Optimal" or status_str == "Feasible":
        f_1_tot = 0
        f_2_tot = 0
        f_3_tot = 0
        f_4_tot = 0
        f_5_tot = 0
        f_6_tot = 0

        data = readData(args.instance_file)
        dataFromFile = readFile(args.instance_file)
        sol_to_store = {}
        for schedule in range(i):
            for p in data.patients.values():
                if a[(p.id, schedule)].solution_value() == 1:
                    f_1_tot += sum(q[schedule].get((p.id, m.id, d.id, 0), 0) * (d.id - p.minimumDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.minimumDay)
                    # f_2 
                    f_2_tot += sum(q[schedule].get((p.id, m.id, d.id, 0), 0) * (d.id - p.targetDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.targetDay)
                    # f_3 
                    f_3_tot += sum(z[schedule].get((p.id, d.id), 0) for d in data.days.values())
                    # f_4
                    f_4_tot += sum(u[schedule].get((p.id, d.id), 0) for d in data.days.values())
                    # f_5
                    f_5_tot += sum(v[schedule].get((p.id, f), 0) for f in p.getFractions())
                    # f_6 "Number of times the machine has been switched to a partialle matched one between fractions"
                    f_6_tot += sum(s[schedule].get((p.id, f), 0) for f in p.getFractions()[:-1])

                    for m in data.machines.values():
                        for d in data.days.values():
                            for w in getWindowsSet(dataFromFile):
                                if x[schedule].get((p.id, m.id, d.id, w), 0) == 1:
                                    for f in p.getFractions():
                                        if q[schedule].get((p.id, m.id, d.id, f)) == 1:
                                            sol_to_store[(p.id, m.id, d.id, w)] = f
        csvDict = {
            'obj': args.obj,
            'code': args.gen,
            'instance': args.instance,
            'time to optimum':f"{elapsed_time:.3f}",
            'time to feasible':  0,
            'objective': obj,
            'solver status': status_str,
            'f1': f_1_tot,
            'f2': f_2_tot,
            'f3': f_3_tot,
            'f4': f_4_tot,
            'f5': f_5_tot,
            'f6': f_6_tot,
            'seed': args.seed,
            'num iterations CG': i-schedulesNumber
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
            'seed': args.seed,
            'num iterations CG': i-schedulesNumber
        }
    return {'pickle': sol_to_store, 'csv': csvDict}