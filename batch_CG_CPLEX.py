import cplex
import random
from readGeneratedData import readFile, readData, getWindowsSet
import copy
import time

def generateSchedules(schedulesNumber, patientsDaily, data, windowsSet):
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
            patients_protocol = [p for p in patientsDaily if p.treatmentProtocol.id == treatment.id]
            patients_protocol.sort(key=lambda x: x.targetDay)
            previousPatientStartDay = 0
            for p in patients_protocol:
                skipFirstSchedule = random.random() > 0.5
                machinesList = p.getAllowedMachines()
                random.shuffle(machinesList)
                m = machinesList[0]
                scheduleFound = False
                windowsList = windowsSet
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

    return {p.id: [i for i in range(schedulesNumber)] for p in patientsDaily}, x, t, q, z, u, v, s

def solveSubProblem(p, alphas, data, windowsSet, c_lambda, c_gamma, c_eta, c_eta_prev, timeLimit):
    # Create a CPLEX model instance
    problem = cplex.Cplex()
    problem.set_log_stream(None)
    problem.set_error_stream(None)
    problem.set_warning_stream(None)
    problem.set_results_stream(None)

    # Set optimization sense (minimization)
    # problem.set_problem_type(cplex.Cplex.problem_type.MIQCP)
    # problem.objective.set_sense(cplex._internal._constants.CPX_MIN)
    problem.objective.set_sense(problem.objective.sense.minimize)
    problem.parameters.timelimit.set(int(timeLimit))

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
    
    var_index = 0

    variable_names = []
    objective_coeffs = []
    lower_bounds = []
    upper_bounds = []
    var_types = []

    for m in data.machines.values():
        for d in data.days.values():
            for w in windowsSet:
                x[(p.id, m.id, d.id, w)] = var_index
                var_index += 1
                variable_names.append(f"x_{p.id}_{m.id}_{d.id}_{w}")
                objective_coeffs.append(c_gamma[(m.id, d.id, w)] * p.getFractionDur())
                lower_bounds.append(0)
                upper_bounds.append(1)
                var_types.append(problem.variables.type.binary)

                t[(p.id, m.id, d.id, w)] = var_index
                var_index += 1
                variable_names.append(f"t_{p.id}_{m.id}_{d.id}_{w}")
                coeff = (c_gamma[(m.id, d.id, w)] * (p.getFirstFractionDur() - p.getFractionDur())) - (d.id * (c_eta_prev - c_eta))
                objective_coeffs.append(coeff)
                lower_bounds.append(0)
                upper_bounds.append(1)
                var_types.append(problem.variables.type.binary)

            for f in p.getFractions():
                q[(p.id, m.id, d.id, f)] = var_index
                var_index += 1
                variable_names.append(f"q_{p.id}_{m.id}_{d.id}_{f}")
                objective_coeffs.append(0)
                lower_bounds.append(0)
                upper_bounds.append(1)
                var_types.append(problem.variables.type.binary)

    f_1[p.id] = var_index
    var_index += 1
    variable_names.append(f"f_1_{p.id}")
    objective_coeffs.append(alpha_1)
    lower_bounds.append(0)
    upper_bounds.append(cplex.infinity)
    var_types.append(problem.variables.type.integer)

    f_2[p.id] = var_index
    var_index += 1
    variable_names.append(f"f_2_{p.id}")
    objective_coeffs.append(alpha_2)
    lower_bounds.append(0)
    upper_bounds.append(cplex.infinity)
    var_types.append(problem.variables.type.integer)

    f_3[p.id] = var_index
    var_index += 1
    variable_names.append(f"f_3_{p.id}")
    objective_coeffs.append(alpha_3)
    lower_bounds.append(0)
    upper_bounds.append(cplex.infinity)
    var_types.append(problem.variables.type.integer)

    f_4[p.id] = var_index
    var_index += 1
    variable_names.append(f"f_4_{p.id}")
    objective_coeffs.append(alpha_4)
    lower_bounds.append(0)
    upper_bounds.append(cplex.infinity)
    var_types.append(problem.variables.type.integer)

    f_5[p.id] = var_index
    var_index += 1
    variable_names.append(f"f_5_{p.id}")
    objective_coeffs.append(alpha_5)
    lower_bounds.append(0)
    upper_bounds.append(cplex.infinity)
    var_types.append(problem.variables.type.integer)

    f_6[p.id] = var_index
    var_index += 1
    variable_names.append(f"f_6_{p.id}")
    objective_coeffs.append(alpha_6)
    lower_bounds.append(0)
    upper_bounds.append(cplex.infinity)
    var_types.append(problem.variables.type.integer)

    for d in data.days.values():
        z[(p.id, d.id)] = var_index
        var_index += 1
        variable_names.append(f"z_{p.id}_{d.id}")
        objective_coeffs.append(0)
        lower_bounds.append(0)
        upper_bounds.append(1)
        var_types.append(problem.variables.type.binary)

        u[(p.id, d.id)] = var_index
        var_index += 1
        variable_names.append(f"u_{p.id}_{d.id}")
        objective_coeffs.append(0)
        lower_bounds.append(0)
        upper_bounds.append(windowsSet[-1])
        var_types.append(problem.variables.type.integer)

        for w in windowsSet:
            y[(p.id, d.id, w)] = var_index
            var_index += 1
            variable_names.append(f"y_{p.id}_{d.id}_{w}")
            objective_coeffs.append(0)
            lower_bounds.append(0)
            upper_bounds.append(1)
            var_types.append(problem.variables.type.binary)
    for f in p.getFractions()[:-1]:
        v[(p.id, f)] = var_index
        var_index += 1
        variable_names.append(f"v_{p.id}_{f}")
        objective_coeffs.append(0)
        lower_bounds.append(0)
        upper_bounds.append(1)
        var_types.append(problem.variables.type.binary)

        s[(p.id, f)] = var_index
        var_index += 1
        variable_names.append(f"s_{p.id}_{f}")
        objective_coeffs.append(0)
        lower_bounds.append(0)
        upper_bounds.append(1)
        var_types.append(problem.variables.type.binary)

    v[(p.id, p.getFractions()[-1])] = var_index
    var_index += 1
    variable_names.append(f"v_{p.id}_{p.getFractions()[-1]}")
    objective_coeffs.append(0)
    lower_bounds.append(0)
    upper_bounds.append(1)
    var_types.append(problem.variables.type.binary)


    # Constraints for objective function
    constraints = []
    rightHandSide = []
    constraint_senses = []
    const_names = []
    
    constraints.append([
        [q[(p.id, m.id, d.id, 0)] for d in data.days.values() for m in data.machines.values() if d.id >= p.minimumDay] + [f_1[p.id]],
        [(d.id - p.minimumDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.minimumDay] + [-1]
    ])
    rightHandSide.append(0)
    constraint_senses.append("E")
    const_names.append(f'f_1_{p.id}')
    # f_1 
    # solver.Add(sum(q[(p.id, m.id, d.id, 0)] * (d.id - p.minimumDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.minimumDay) == f_1[p.id])
    
    constraints.append([
        [q[(p.id, m.id, d.id, 0)] for d in data.days.values() for m in data.machines.values() if d.id >= p.targetDay] + [f_2[p.id]],
        [(d.id - p.targetDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.targetDay] + [-1]
    ])
    rightHandSide.append(0)
    constraint_senses.append("E")
    const_names.append(f'f_2_{p.id}')
    # f_2 
    # solver.Add(sum(q[(p.id, m.id, d.id, 0)] * (d.id - p.targetDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.targetDay) == f_2[p.id])
    
    constraints.append([
        [z[(p.id, d.id)] for d in data.days.values()] + [f_3[p.id]],
        [1 for d in data.days.values()] + [-1]
    ])
    rightHandSide.append(0)
    constraint_senses.append("E")
    const_names.append(f'f_3_{p.id}')
    # f_3 
    # solver.Add(sum(z[(p.id, d.id)] for d in data.days.values()) == f_3[p.id])

    constraints.append([
        [u[(p.id, d.id)] for d in data.days.values()] + [f_4[p.id]],
        [1 for d in data.days.values()] + [-1]
    ])
    rightHandSide.append(0)
    constraint_senses.append("E")
    const_names.append(f'f_4_{p.id}')
    # f_4
    # solver.Add(sum(u[(p.id, d.id)] for d in data.days.values()) == f_4[p.id])

    constraints.append([
        [v[(p.id, f)] for f in p.getFractions()] + [f_5[p.id]],
        [1 for f in p.getFractions()] + [-1]
    ])
    rightHandSide.append(0)
    constraint_senses.append("E")
    const_names.append(f'f_5_{p.id}')
    # f_5
    # solver.Add(sum(v[(p.id, f)] for f in p.getFractions()) == f_5[p.id])

    constraints.append([
        [s[(p.id, f)] for f in p.getFractions()[:-1]] + [f_6[p.id]],
        [1 for f in p.getFractions()[:-1]] + [-1]
    ])
    rightHandSide.append(0)
    constraint_senses.append("E")
    const_names.append(f'f_6_{p.id}')
    # f_6 "Number of times the machine has been switched to a partialle matched one between fractions"
    # solver.Add(sum(s[(p.id, f)] for f in p.getFractions()[:-1]) == f_6[p.id])

    # Constraints
    days_list = list(data.days.values())

    fractions = p.getFractionsNumber()
    for ind_mm, matchedMachines in enumerate(data.allBM):
        for f in range(fractions-1):
            prev_d = days_list[0]
            for d in days_list[1:]:
                constraints.append([
                    [q[(p.id, m.id, prev_d.id, f)] for m in matchedMachines] + [q[(p.id, m.id, d.id, f+1)] for m in matchedMachines],
                    [1 for m in matchedMachines] + [-1 for m in matchedMachines]
                ])
                rightHandSide.append(0)
                constraint_senses.append("E")
                const_names.append(f'c_2_{p.id}_{ind_mm}_{f}_{d.id}')
                # constr 2 "Fractions must be consecutive by days and only on all beam matched machines"
                # solver.Add(
                #     sum(q[(p.id, m.id, prev_d.id, f)] for m in matchedMachines) ==
                #     sum(q[(p.id, m.id, d.id, f+1)] for m in matchedMachines)
                # )
                prev_d = d
    for f in p.getFractions():
        constraints.append([
            [q[(p.id, m.id, d.id, f)] for m in data.machines.values() for d in data.days.values()],
            [1 for m in data.machines.values() for d in data.days.values()]
        ])
        rightHandSide.append(1)
        constraint_senses.append("E")
        const_names.append(f'c_3_{p.id}_{f}')
        # constr 3 "Fraction f must be scheduled at least and at most once"
        # solver.Add(
        #     sum(q[(p.id, m.id, d.id, f)] for m in data.machines.values() for d in data.days.values()) == 1
        # )

    for m in data.machines.values():
        for d in data.days.values():
            constraints.append([
                [q[(p.id, m.id, d.id, 0)]] + [t[(p.id, m.id, d.id, w)] for w in windowsSet],
                [1] + [-1 for w in windowsSet]
            ])
            rightHandSide.append(0)
            constraint_senses.append("E")
            const_names.append(f'c_4_{p.id}_{m.id}_{d.id}')
            # constr 4 "The first fraction for patient p is scheduled on machine m on day d, in any window,"
            # solver.Add(
            #     q[(p.id, m.id, d.id, 0)] == 
            #     sum(t[(p.id, m.id, d.id, w)] for w in windowsSet)
            # )
            for w in windowsSet:
                constraints.append([
                    [t[(p.id, m.id, d.id, w)]] + [x[(p.id, m.id, d.id, w)]],
                    [1] + [-1]
                ])
                rightHandSide.append(0)
                constraint_senses.append("L")
                const_names.append(f'c_5_{p.id}_{m.id}_{d.id}_{w}')
                # constr 5 "Correct window w for the first fraction."
                # solver.Add(
                #     t[(p.id, m.id, d.id, w)] <=
                #     x[(p.id, m.id, d.id, w)]
                # )
            if (d.id > len(data.days) - p.getFractionsNumber() or d.id < p.minimumDay or d not in p.allowedDays): # Assumo d_min = 0
                constraints.append([
                    [q[(p.id, m.id, d.id, 0)]],
                    [1]
                ])
                rightHandSide.append(0)
                constraint_senses.append("E")
                const_names.append(f'c_6_{p.id}_{m.id}_{d.id}')
                # constr 6
                # solver.Add(
                #     q[(p.id, m.id, d.id, 0)] == 0
                # )
            for f in p.getFractions():
                if (m not in p.getAllowedMachines() or (f < d.id and (d.id - f) > (len(data.days) - p.getFractionsNumber()))): 
                    constraints.append([
                        [q[(p.id, m.id, d.id, f)]],
                        [1]
                    ])
                    rightHandSide.append(0)
                    constraint_senses.append("E")
                    const_names.append(f'c_7_{p.id}_{m.id}_{d.id}_{f}')
                    # constr 7
                    # solver.Add(
                    #     q[(p.id, m.id, d.id, f)] == 0
                    # )
            constraints.append([
                [x[(p.id, m.id, d.id, w)] for w in windowsSet] + [q[(p.id, m.id, d.id, f)] for f in p.getFractions()],
                [1 for w in windowsSet] + [-1 for f in p.getFractions()]
            ])
            rightHandSide.append(0)
            constraint_senses.append("E")
            const_names.append(f'c_8_{p.id}_{m.id}_{d.id}')
            # constr 8
            # solver.Add(
            #     sum(x[(p.id, m.id, d.id, w)] for w in windowsSet) ==
            #     sum(q[(p.id, m.id, d.id, f)] for f in p.getFractions())
            # )
    
    for ind_d in range(len(days_list)):
        d = days_list[ind_d]
        d_next = days_list[ind_d+1] if ind_d+1 < len(days_list) else None
        constraints.append([
            [y[(p.id, d.id, w)] for w in windowsSet],
            [1 for w in windowsSet]
        ])
        rightHandSide.append(1)
        constraint_senses.append("E")
        const_names.append(f'c_12_{p.id}_{d.id}')
        # constr 12
        # solver.Add(
        #     sum(y[(p.id, d.id, w)] for w in windowsSet) == 1
        # )
        for w in windowsSet:
            constraints.append([
                [y[(p.id, d.id, w)]] + [x[(p.id, m.id, d.id, w)] for m in data.machines.values()],
                [1] + [-1 for m in data.machines.values()]
            ])
            rightHandSide.append(0)
            constraint_senses.append("G")
            const_names.append(f'c_11_{p.id}_{d.id}_{w}')
            # constr 11
            # solver.Add(
            #     y[(p.id, d.id, w)] >=
            #     sum(x[(p.id, m.id, d.id, w)] for m in data.machines.values())
            # )
            if d_next != None:
                constraints.append([
                    [z[(p.id, d.id)]] + [y[(p.id, d.id, w)], y[(p.id, d_next.id, w)]],
                    [1] + [-1, 1]
                ])
                rightHandSide.append(0)
                constraint_senses.append("G")
                const_names.append(f'c_13_{p.id}_{d.id}_{w}')
                # constr 13
                # solver.Add(
                #     z[(p.id, d.id)] >=
                #     y[(p.id, d.id, w)] - y[(p.id, d_next.id, w)]
                # )
                constraints.append([
                    [z[(p.id, d.id)]] + [y[(p.id, d_next.id, w)], y[(p.id, d.id, w)]],
                    [1] + [-1, 1]
                ])
                rightHandSide.append(0)
                constraint_senses.append("G")
                const_names.append(f'c_14_{p.id}_{d.id}_{w}')
                # constr 14
                # solver.Add(
                #     z[(p.id, d.id)] >=
                #     y[(p.id, d_next.id, w)] - y[(p.id, d.id, w)]
                # )
        if p.twPref != None:
            constraints.append([
                [u[(p.id, d.id)]] + [x[(p.id, m.id, d.id, w)] for m in data.machines.values() for w in windowsSet],
                [1] + [-1 * abs(w - p.twPref) for m in data.machines.values() for w in windowsSet]
            ])
            rightHandSide.append(0)
            constraint_senses.append("E")
            const_names.append(f'c_15_{p.id}_{d.id}')
            # constr 15
            # solver.Add(
            #     u[(p.id, d.id)] == 
            #     sum(x[(p.id, m.id, d.id, w)] * abs(w - p.twPref) for m in data.machines.values() for w in windowsSet)
            # )
        else:
            constraints.append([
                [u[(p.id, d.id)]],
                [1]
            ])
            rightHandSide.append(0)
            constraint_senses.append("E")
            const_names.append(f'c_16_{p.id}_{d.id}')
            # constr 16
            # solver.Add(
            #     u[(p.id, d.id)] == 0
            # )
    for f in range(p.getFractionsNumber()):
        for ind_cbm, c_bm in enumerate(data.completelyBM):
            if f+1 < p.getFractionsNumber():
                constraints.append([
                    [s[(p.id, f)]] + [q[(p.id, m.id, d.id, f)] for d in data.days.values() for m in c_bm] + [q[(p.id, m.id, d.id, f+1)] for d in data.days.values() for m in c_bm],
                    [1] + [-1 for d in data.days.values() for m in c_bm] + [1 for d in data.days.values() for m in c_bm]
                ])
                rightHandSide.append(0)
                constraint_senses.append("G")
                const_names.append(f'c_17_{p.id}_{d.id}_{f}_{ind_cbm}')
                # constr 17
                # solver.Add(
                #     s[(p.id, f)] >=
                #     sum(q[(p.id, m.id, d.id, f)] - q[(p.id, m.id, d.id, f+1)] for d in data.days.values() for m in c_bm)
                # )
        constraints.append([
            [v[(p.id, f)]] + [q[(p.id, m.id, d.id, f)] for d in data.days.values() for m in data.machines.values() if m not in p.getPreferredMachines()],
            [1] + [-1 for d in data.days.values() for m in data.machines.values() if m not in p.getPreferredMachines()]
        ])
        rightHandSide.append(0)
        constraint_senses.append("E")
        const_names.append(f'c_18_{p.id}_{d.id}_{f}')
        # constr 18
        # solver.Add(
        #     v[(p.id, f)] ==
        #     sum(q[(p.id, m.id, d.id, f)] for d in data.days.values() for m in data.machines.values() if m not in p.getPreferredMachines())
            # )


    for m in data.machines.values():
        for d in data.days.values():
            for w in windowsSet:
                available = data.timeWindows[f"{d.id}_{m.id}_{w}"].capacity - data.timeWindows[f"{d.id}_{m.id}_{w}"].occupation
                available = available if available >= 0 else 0

                constraints.append([
                    [x[(p.id, m.id, d.id, w)], t[(p.id, m.id, d.id, w)]],
                    [p.getFractionDur(), (p.getFirstFractionDur() - p.getFractionDur())]
                ])
                rightHandSide.append(available)
                constraint_senses.append("L")
                const_names.append(f'c_9_{p.id}_{m.id}_{d.id}_{w}')
                # constr 32
                # solver.Add(
                #     (x[(p.id, m.id, d.id, w)] - t[(p.id, m.id, d.id, w)]) * p.getFractionDur() + t[(p.id, m.id, d.id, w)] * p.getFirstFractionDur() <= 
                #     available
                # )

    problem.variables.add(obj=objective_coeffs,
                        lb=lower_bounds,
                        ub=upper_bounds,
                        names=variable_names,
                        types=var_types)
    
    # Add constant to the objective function
    problem.objective.set_offset(-c_lambda)  # This adds "-c_lambda" to the objective function

    problem.linear_constraints.add(lin_expr=constraints,
                               senses=constraint_senses,
                               rhs=rightHandSide,
                               names=const_names)


    # Capture the time before solving
    start_time = problem.get_time()

    # Solve the problem
    problem.solve()

    # Capture the time after solving
    end_time = problem.get_time()

    # Compute the elapsed time
    solver_time = end_time - start_time

    #print(f"Solver time: {solver_time:.4f} seconds")

    status = problem.solution.get_status()
    status_str = problem.solution.get_status_string()
    #print(f"Solution status: {status} ({status_str})")

    solutions = {
        'x': {},
        't': {},
        'q': {},
        'z': {},
        'u': {},
        'v': {},
        's': {},
    }  

    if status in [1, 101, 102, 105, 107, 109, 111, 113, 116]:
        solution_values = problem.solution.get_values()
        for m in data.machines.values():
            for d in data.days.values():
                for w in windowsSet:
                    solutions['x'][(p.id, m.id, d.id, w)] = solution_values[x[(p.id, m.id, d.id, w)]]
                    solutions['t'][(p.id, m.id, d.id, w)] = solution_values[t[(p.id, m.id, d.id, w)]]
                for f in p.getFractions():
                    solutions['q'][(p.id, m.id, d.id, f)] = solution_values[q[(p.id, m.id, d.id, f)]]
        for d in data.days.values():
            solutions['z'][(p.id, d.id)] = solution_values[z[(p.id, d.id)]]
            solutions['u'][(p.id, d.id)] = solution_values[u[(p.id, d.id)]]
        for f in p.getFractions()[:-1]:
            solutions['v'][(p.id, f)] = solution_values[v[(p.id, f)]]
            solutions['s'][(p.id, f)] = solution_values[s[(p.id, f)]]
        solutions['v'][(p.id, p.getFractions()[-1])] = solution_values[v[(p.id, p.getFractions()[-1])]]
        
        return solutions['x'], solutions['t'], solutions['q'], solutions['z'], solutions['u'], solutions['v'], solutions['s'], problem.solution.get_objective_value()   
    else:
        return None



def initializeMasterProblem(problem, patientsDaily, data, windowsSet, alphas, schedules, x, t, q, z, u, v, s, relaxed = True):
    f_1 = {}
    f_2 = {}
    f_3 = {}
    f_4 = {}
    f_5 = {}
    f_6 = {}
    c = {}
    a = {}

    constraints_ind = {'c_lambda': {}, 'c_gamma': {}, 'c_eta': {}}
    c_lambda = {}
    c_gamma = {}
    c_eta = {}
    
    var_index = 0
    constr_index = 0

    variable_names = []
    objective_coeffs = []
    lower_bounds = []
    upper_bounds = []
    var_types = []

    constraints = []
    rightHandSide = []
    constraint_senses = []
    const_names = []

    for p in patientsDaily:
        for i in schedules[p.id]: 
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
                alphas['alpha_1']*f_1[(p.id, i)],
                alphas['alpha_2']*f_2[(p.id, i)],
                alphas['alpha_3']*f_3[(p.id, i)], 
                alphas['alpha_4']*f_4[(p.id, i)], 
                alphas['alpha_5']*f_5[(p.id, i)], 
                alphas['alpha_6']*f_6[(p.id, i)]
            ])

            a[(p.id, i)] = var_index
            var_index += 1
            variable_names.append(f"a_{p.id}_{i}")
            objective_coeffs.append(c[(p.id, i)])
            lower_bounds.append(0)
            upper_bounds.append(1)
            if relaxed:
                var_types.append(problem.variables.type.continuous)
                # a[(p.id, i)] = solver.NumVar(0, 1, f"a_{p.id}_{i}")
            else:
                var_types.append(problem.variables.type.binary)
                # a[(p.id, i)] = solver.IntVar(0, 1, f"a_{p.id}_{i}")



    
        constraints.append([
            [a[(p.id, i)] for i in schedules[p.id]],
            [1 for i in schedules[p.id]]
        ])
        rightHandSide.append(1)
        constraint_senses.append("E")
        const_names.append(f'c_lambda_{p.id}')
        constraints_ind['c_lambda'][p.id] = constr_index
        constr_index += 1
        # Constr 27
        # constraints_ind['c_lambda'][p.id] = solver.Add(
        #     sum(a[(p.id, i)] for i in schedules[p.id]) == 1
        # )

    for m in data.machines.values():
        for d in data.days.values():
            for w in windowsSet:
                # constr 28
                available = data.timeWindows[f"{d.id}_{m.id}_{w}"].capacity - data.timeWindows[f"{d.id}_{m.id}_{w}"].occupation
                available = available if available >= 0 else 0

                constraints.append([
                    [
                        a[(p.id, i)]
                        for p in patientsDaily 
                        for i in schedules[p.id]
                    ],
                    [
                        (
                            (
                                x[i].get((p.id, m.id, d.id, w), 0) 
                                - t[i].get((p.id, m.id, d.id, w), 0)
                            ) * p.getFractionDur() 
                            + t[i].get((p.id, m.id, d.id, w), 0) * p.getFirstFractionDur()
                        ) 
                        for p in patientsDaily 
                        for i in schedules[p.id]
                    ]
                ])
                rightHandSide.append(available)
                constraint_senses.append("L")
                const_names.append(f'c_gamma_{m.id}_{d.id}_{w}')
                constraints_ind['c_gamma'][(m.id, d.id, w)] = constr_index
                constr_index += 1

                # constraints_ind['c_gamma'][(m.id, d.id, w)] = solver.Add(
                #     sum(a[(p.id, i)]*((x[i].get((p.id, m.id, d.id, w), 0) - t[i].get((p.id, m.id, d.id, w), 0)) * p.getFractionDur() + t[i].get((p.id, m.id, d.id, w), 0) * p.getFirstFractionDur()) for p in patientsDaily for i in schedules[p.id]) <=
                #     available
                # )

    for treatment in data.treatments.values():
        patients_protocol = [p for p in patientsDaily if p.treatmentProtocol.id == treatment.id]
        patients_protocol.sort(key=lambda x: x.targetDay)
        for ind_p in range(len(patients_protocol)-1):
            constraints.append([
                [a[(patients_protocol[ind_p].id, i)] for i in schedules[patients_protocol[ind_p].id]] + [a[(patients_protocol[ind_p+1].id, i)] for i in schedules[patients_protocol[ind_p+1].id]],
                [sum(d.id*sum(t[i].get((patients_protocol[ind_p].id, m.id, d.id, w), 0) for m in data.machines.values() for w in windowsSet) for d in data.days.values()) for i in schedules[patients_protocol[ind_p].id]] + [-sum(d.id*sum(t[i].get((patients_protocol[ind_p+1].id, m.id, d.id, w), 0) for m in data.machines.values() for w in windowsSet) for d in data.days.values()) for i in schedules[patients_protocol[ind_p+1].id]]
            ])
            rightHandSide.append(0)
            constraint_senses.append("L")
            const_names.append(f'c_eta_{treatment.id}_{patients_protocol[ind_p].id}')
            constraints_ind['c_eta'][(treatment.id, patients_protocol[ind_p].id)] = constr_index
            constr_index += 1
            # constr 29
            # constraints_ind['c_eta'][(treatment.id, patients_protocol[ind_p].id)] = solver.Add(
            #     sum(a[(patients_protocol[ind_p].id, i)]*sum(d.id*sum(t[i].get((patients_protocol[ind_p].id, m.id, d.id, w), 0) for m in data.machines.values() for w in windowsSet) for d in data.days.values()) for i in schedules[patients_protocol[ind_p].id]) <=
            #     sum(a[(patients_protocol[ind_p+1].id, i)]*sum(d.id*sum(t[i].get((patients_protocol[ind_p+1].id, m.id, d.id, w), 0) for m in data.machines.values() for w in windowsSet) for d in data.days.values()) for i in schedules[patients_protocol[ind_p+1].id])
            # )

    if relaxed: 
        problem.variables.add(obj=objective_coeffs,
                            lb=lower_bounds,
                            ub=upper_bounds,
                            names=variable_names)
    else:
        problem.variables.add(obj=objective_coeffs,
                            lb=lower_bounds,
                            ub=upper_bounds,
                            names=variable_names,
                            types=var_types)

    
    # Add constant to the objective function
    problem.objective.set_offset(1)  # This adds "+1" to the objective function

    problem.linear_constraints.add(lin_expr=constraints,
                               senses=constraint_senses,
                               rhs=rightHandSide,
                               names=const_names)
    
    c_lambda, c_gamma, c_eta, status_str, status, obj = solveMasterProblem(problem, patientsDaily, data, windowsSet, constraints_ind, relaxed)

    return c_lambda, c_gamma, c_eta, constraints_ind, a, status_str, status, obj


    

def addColumnPrimal(problem, patientsDaily, data, windowsSet, constraints, scheduleNum, alphas, x, t, q, z, u, v, s, a):
    for p in patientsDaily:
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
            alphas['alpha_1']*f_1,
            alphas['alpha_2']*f_2,
            alphas['alpha_3']*f_3, 
            alphas['alpha_4']*f_4, 
            alphas['alpha_5']*f_5, 
            alphas['alpha_6']*f_6
        ])

        # a[(p.id, scheduleNum)] = solverMaster.NumVar(0, 1, f"a_{p.id}_{scheduleNum}")

        a[(p.id, scheduleNum)] = problem.variables.get_num()
        variable_name = [f"a_{p.id}_{scheduleNum}"]
        objective_coeff = [c]
        lower_bound = [0]
        upper_bound = [1]
        var_type = [problem.variables.type.continuous]

        problem.variables.add(obj=objective_coeff,
                        lb=lower_bound,
                        ub=upper_bound,
                        names=variable_name)
                        #types=var_type)

       

        '''
        linear_constraints.set_coefficients(row, col, val)
                row and col must be indices or names of a linear constraint
                and variable, respectively.  The corresponding coefficient
                is set to val.
        '''

        problem.linear_constraints.set_coefficients(
            constraints['c_lambda'][p.id], 
            a[(p.id, scheduleNum)], 
            1
        )
        # constr 27
        # constraints['c_lambda'][p.id].SetCoefficient(a[(p.id, scheduleNum)], 1)
        
        
        # constr 28
        for m in data.machines.values():
            for d in data.days.values():
                for w in windowsSet:
                    problem.linear_constraints.set_coefficients(
                        constraints['c_gamma'][(m.id, d.id, w)], 
                        a[(p.id, scheduleNum)], 
                        ((x[scheduleNum].get((p.id, m.id, d.id, w), 0) - t[scheduleNum].get((p.id, m.id, d.id, w), 0)) * p.getFractionDur() + t[scheduleNum].get((p.id, m.id, d.id, w), 0) * p.getFirstFractionDur())
                    )
                    # constr 28
                    # constraints['c_gamma'][(m.id, d.id, w)].SetCoefficient(
                    #     a[(p.id, scheduleNum)], 
                    #     ((x[scheduleNum].get((p.id, m.id, d.id, w), 0) - t[scheduleNum].get((p.id, m.id, d.id, w), 0)) * p.getFractionDur() + t[scheduleNum].get((p.id, m.id, d.id, w), 0) * p.getFirstFractionDur())
                    # )

    for treatment in data.treatments.values():
        patients_protocol = [p for p in patientsDaily if p.treatmentProtocol.id == treatment.id]
        patients_protocol.sort(key=lambda x: x.targetDay)
        for ind_p in range(len(patients_protocol)-1):
            problem.linear_constraints.set_coefficients(
                constraints['c_eta'][(treatment.id, patients_protocol[ind_p].id)], 
                a[(patients_protocol[ind_p].id, scheduleNum)], 
                sum(d.id*sum(t[scheduleNum].get((patients_protocol[ind_p].id, m.id, d.id, w), 0) for m in data.machines.values() for w in windowsSet) for d in data.days.values())
            )
            problem.linear_constraints.set_coefficients(
                constraints['c_eta'][(treatment.id, patients_protocol[ind_p].id)], 
                a[(patients_protocol[ind_p+1].id, scheduleNum)], 
                sum(d.id*sum(t[scheduleNum].get((patients_protocol[ind_p+1].id, m.id, d.id, w), 0) for m in data.machines.values() for w in windowsSet) for d in data.days.values())
            )
            # constr 29
            # constraints['c_eta'][(treatment.id, patients_protocol[ind_p].id)].SetCoefficient(a[(patients_protocol[ind_p].id, scheduleNum)], sum(d.id*sum(t[scheduleNum].get((patients_protocol[ind_p].id, m.id, d.id, w), 0) for m in data.machines.values() for w in windowsSet) for d in data.days.values()))
            # constraints['c_eta'][(treatment.id, patients_protocol[ind_p].id)].SetCoefficient(a[(patients_protocol[ind_p+1].id, scheduleNum)], sum(d.id*sum(t[scheduleNum].get((patients_protocol[ind_p+1].id, m.id, d.id, w), 0) for m in data.machines.values() for w in windowsSet) for d in data.days.values()))
    
    c_lambda, c_gamma, c_eta, status_str, status, obj = solveMasterProblem(problem, patientsDaily, data, windowsSet, constraints)

    return c_lambda, c_gamma, c_eta, constraints, a, status_str, status, obj
 

def solveMasterProblem(problem, patientsDaily, data, windowsSet, constraints, relaxed = True):
    # Capture the time before solving
    start_time = problem.get_time()

    # Solve the problem
    problem.solve()

    # Capture the time after solving
    end_time = problem.get_time()
    
    # Compute the elapsed time
    solver_time = end_time - start_time

    print(f"Solver time: {solver_time:.4f} seconds")

    status = problem.solution.get_status()
    status_str = problem.solution.get_status_string()
    print(f"Solution status: {status} ({status_str})")

    if status in [1, 101, 102, 105, 107, 109, 111, 113, 116]:
        obj = problem.solution.get_objective_value()

        #c_lambda, c_gamma, c_eta, status_str, obj = solveMasterProblem(solver, data, dataFromFile, constraints, relaxed)
        c_lambda = {}
        c_gamma = {}
        c_eta = {}
        if relaxed:
            for m in data.machines.values():
                for d in data.days.values():
                    for w in windowsSet:
                        c_gamma[(m.id, d.id, w)] = problem.solution.get_dual_values(constraints['c_gamma'][(m.id, d.id, w)])

            for p in patientsDaily:
                c_lambda[p.id] = problem.solution.get_dual_values(constraints['c_lambda'][p.id])

            for treatment in data.treatments.values():
                patients_protocol = [p for p in patientsDaily if p.treatmentProtocol.id == treatment.id]
                patients_protocol.sort(key=lambda x: x.targetDay)
                for ind_p in range(len(patients_protocol)-1):
                    c_eta[(treatment.id, patients_protocol[ind_p].id)] = problem.solution.get_dual_values(constraints['c_eta'][(treatment.id, patients_protocol[ind_p].id)])
                    
        return c_lambda, c_gamma, c_eta, status_str, status, obj
    else:
        return None, None, None, status_str, status, None
    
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

def solveBatch(patientsDaily, alphas, data, windowsSet, costFunctions, sol_to_store, time_limit):
    problemMaster = cplex.Cplex()

    schedulesNumber = 75

    schedules, x, t, q, z, u, v, s = generateSchedules(schedulesNumber, patientsDaily, data, windowsSet)

    print("Schedule Generated")

    # Capture the time before solving
    start_time = time.time()
    c_lambda, c_gamma, c_eta, constraints, a, status_str, status,obj = initializeMasterProblem(problemMaster, patientsDaily, data, windowsSet, alphas, schedules, x, t, q, z, u, v, s)
    
    i = schedulesNumber
    negativeReducedCosts = True
    elapsed_time = time.time() - start_time
    solvedMIP = False

    print("Master problem initialized, elapsed time: ", elapsed_time)

    problemMasterMIP = cplex.Cplex()
    problemMasterMIP.set_log_stream(None)
    problemMasterMIP.set_error_stream(None)
    problemMasterMIP.set_warning_stream(None)
    problemMasterMIP.set_results_stream(None)

    while negativeReducedCosts and elapsed_time < time_limit:
        print(f'iteration: {i}')
        x.append({})
        t.append({})
        q.append({})
        z.append({})
        u.append({})
        v.append({})
        s.append({})

        negativeReducedCosts = False
        for p in patientsDaily:
            elapsed_time = (time.time() - start_time)
            
            if elapsed_time >= time_limit:
                print("During sub problem, the time limit has been reached")
                #schedules[p.id].remove(i)
                break
            
            lambda_p = c_lambda[p.id]
            eta_p = c_eta.get((p.treatmentProtocol.id, p.id), 0)
            eta_prev = getPrevOfKey(c_eta, (p.treatmentProtocol.id, p.id)) if c_eta.get((p.treatmentProtocol.id, p.id)) != None else 0
            
            timeLimit = time_limit - elapsed_time
            
            #should I modify the overall schedule in some way to get feasible patient schedule?
            subResult = solveSubProblem(p, alphas, data, windowsSet, lambda_p, c_gamma, eta_p, eta_prev, timeLimit)
            
            if subResult is None:
                print("Sub problem was not feasible")
                print("Elapsed time: ", (time.time() - start_time))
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
        if (negativeReducedCosts and elapsed_time < time_limit):
            problemMaster.parameters.timelimit.set(int(time_limit - elapsed_time)+1)
            c_lambda, c_gamma, c_eta, constraints, a, status_str, status,obj = addColumnPrimal(problemMaster, patientsDaily, data, windowsSet, constraints, i, alphas, x, t, q, z, u, v, s, a)
            i += 1
            elapsed_time = (time.time() - start_time)
        else:
            #solve with mip
            print("Solving with MIP cause time limit exceeded")
            c_lambda, c_gamma, c_eta, constraints, a, status_str, status,obj = initializeMasterProblem(problemMasterMIP, patientsDaily, data, windowsSet, alphas, schedules, x, t, q, z, u, v, s, False)
            elapsed_time = (time.time() - start_time)
            solvedMIP = True
            break

    if not solvedMIP:
        print("Solving with MIP")
        c_lambda, c_gamma, c_eta, constraints, a, status_str, status,obj = initializeMasterProblem(problemMasterMIP, patientsDaily, data, windowsSet, alphas, schedules, x, t, q, z, u, v, s, False)
        elapsed_time = (time.time() - start_time)

    
    if status in [1, 101, 102, 105, 107, 109, 111, 113, 116]:
        f_1 = {}
        f_2 = {}
        f_3 = {}
        f_4 = {}
        f_5 = {}
        f_6 = {}

        solution_values = problemMasterMIP.solution.get_values()
        sol_to_store = {}
        for p in patientsDaily:
            for schedule in range(i+1):
                sol_index = a.get((p.id, schedule), None)
                if sol_index is not None and solution_values[sol_index] == 1:
                    costFunctions['f_1'][p.id] = sum(q[schedule].get((p.id, m.id, d.id, 0), 0) * (d.id - p.minimumDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.minimumDay)
                    # f_2 
                    costFunctions['f_2'][p.id] = sum(q[schedule].get((p.id, m.id, d.id, 0), 0) * (d.id - p.targetDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.targetDay)
                    # f_3 
                    costFunctions['f_3'][p.id] = sum(z[schedule].get((p.id, d.id), 0) for d in data.days.values())
                    # f_4
                    costFunctions['f_4'][p.id] = sum(u[schedule].get((p.id, d.id), 0) for d in data.days.values())
                    # f_5
                    costFunctions['f_5'][p.id] = sum(v[schedule].get((p.id, f), 0) for f in p.getFractions())
                    # f_6 "Number of times the machine has been switched to a partialle matched one between fractions"
                    costFunctions['f_6'][p.id] = sum(s[schedule].get((p.id, f), 0) for f in p.getFractions()[:-1])

                    for m in data.machines.values():
                        for d in data.days.values():
                            for w in windowsSet:
                                if x[schedule].get((p.id, m.id, d.id, w), 0) == 1:
                                    for f in p.getFractions():
                                        if q[schedule].get((p.id, m.id, d.id, f)) == 1:
                                            sol_to_store[(p.id, m.id, d.id, w)] = f
    
    print(f"f_1 sum: {sum(costFunctions['f_1'][p.id] for p in patientsDaily)}")
    print(f"f_2 sum: {sum(costFunctions['f_2'][p.id] for p in patientsDaily)}")
    print(f"f_3 sum: {sum(costFunctions['f_3'][p.id] for p in patientsDaily)}")
    print(f"f_4 sum: {sum(costFunctions['f_4'][p.id] for p in patientsDaily)}")
    print(f"f_5 sum: {sum(costFunctions['f_5'][p.id] for p in patientsDaily)}")
    print(f"f_6 sum: {sum(costFunctions['f_6'][p.id] for p in patientsDaily)}")
    print('---------------------')
   
    return data, costFunctions, sol_to_store, status, i-schedulesNumber


def solve(args, alphas):
    random.seed(args.seed)
    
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
    count = 0
    feasibility = True
    total_iterations = []
    start_time = time.time()
    for patientsDaily in patientsBatch:
        count += len(patientsDaily)
        print(f"{count} out of {len(patientsList)} patients")
        data, costFunctions, sol_to_store, status, iterations = solveBatch(patientsDaily, alphas[args.obj], data, getWindowsSet(dataFromFile), costFunctions, sol_to_store, args.time_limit-(time.time() - start_time))
        total_iterations.append(iterations)
        if status not in [1, 101, 102, 105, 107, 109, 111, 113, 116]:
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
            'seed': args.seed,
            'num iterations CG': total_iterations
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
            'seed': args.seed ,
            'num iterations CG': '---'
        }

    return {'pickle': sol_to_store, 'csv': csvDict}