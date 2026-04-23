import argparse
import cplex
#from readData import readFile, readData, getWindowsSet
from readGeneratedData import readFile, readData, getWindowsSet
import time

def solveBatch(patientsDaily, alphas, data, windowsSet, costFunctions, sol_to_store, time_limit, seed):
    # Create a CPLEX model instance
    problem = cplex.Cplex()
    problem.set_log_stream(None)
    problem.set_error_stream(None)
    problem.set_warning_stream(None)
    problem.set_results_stream(None)
    problem.parameters.randomseed = seed

    # Set optimization sense (minimization)
    # problem.set_problem_type(cplex.Cplex.problem_type.MIQCP)
    # problem.objective.set_sense(cplex._internal._constants.CPX_MIN)
    problem.objective.set_sense(problem.objective.sense.minimize)
    problem.parameters.timelimit.set(time_limit)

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

    for p in patientsDaily:
        for m in data.machines.values():
            for d in data.days.values():
                for w in windowsSet:
                    x[(p.id, m.id, d.id, w)] = var_index
                    var_index += 1
                    variable_names.append(f"x_{p.id}_{m.id}_{d.id}_{w}")
                    objective_coeffs.append(0)
                    lower_bounds.append(0)
                    upper_bounds.append(1)
                    var_types.append(problem.variables.type.binary)

                    t[(p.id, m.id, d.id, w)] = var_index
                    var_index += 1
                    variable_names.append(f"t_{p.id}_{m.id}_{d.id}_{w}")
                    objective_coeffs.append(0)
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

    for p in patientsDaily:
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
    for p in patientsDaily:
        constraints.append([
            [q[(p.id, m.id, d.id, 0)] for d in data.days.values() for m in data.machines.values() if d.id >= p.minimumDay] + [f_1[p.id]],
            [(d.id - p.minimumDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.minimumDay] + [-1]
        ])
        rightHandSide.append(0)
        constraint_senses.append("E")
        const_names.append(f'f_1_{p.id}')
        # f_1 
        # model.add_constr(sum(q[(p.id, m.id, d.id, 0)] * (d.id - p.minimumDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.minimumDay) == f_1[p.id])
        
        constraints.append([
            [q[(p.id, m.id, d.id, 0)] for d in data.days.values() for m in data.machines.values() if d.id >= p.targetDay] + [f_2[p.id]],
            [(d.id - p.targetDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.targetDay] + [-1]
        ])
        rightHandSide.append(0)
        constraint_senses.append("E")
        const_names.append(f'f_2_{p.id}')
        # f_2 
        # model.add_constr(sum(q[(p.id, m.id, d.id, 0)] * (d.id - p.targetDay) * p.getPriorityWeight() for d in data.days.values() for m in data.machines.values() if d.id >= p.targetDay) == f_2[p.id])
        
        constraints.append([
            [z[(p.id, d.id)] for d in data.days.values()] + [f_3[p.id]],
            [1 for d in data.days.values()] + [-1]
        ])
        rightHandSide.append(0)
        constraint_senses.append("E")
        const_names.append(f'f_3_{p.id}')
        # f_3 
        # model.add_constr(sum(z[(p.id, d.id)] for d in data.days.values()) == f_3[p.id])

        constraints.append([
            [u[(p.id, d.id)] for d in data.days.values()] + [f_4[p.id]],
            [1 for d in data.days.values()] + [-1]
        ])
        rightHandSide.append(0)
        constraint_senses.append("E")
        const_names.append(f'f_4_{p.id}')
        # f_4
        # model.add_constr(sum(u[(p.id, d.id)] for d in data.days.values()) == f_4[p.id])

        constraints.append([
            [v[(p.id, f)] for f in p.getFractions()] + [f_5[p.id]],
            [1 for f in p.getFractions()] + [-1]
        ])
        rightHandSide.append(0)
        constraint_senses.append("E")
        const_names.append(f'f_5_{p.id}')
        # f_5
        # model.add_constr(sum(v[(p.id, f)] for f in p.getFractions()) == f_5[p.id])

        constraints.append([
            [s[(p.id, f)] for f in p.getFractions()[:-1]] + [f_6[p.id]],
            [1 for f in p.getFractions()[:-1]] + [-1]
        ])
        rightHandSide.append(0)
        constraint_senses.append("E")
        const_names.append(f'f_6_{p.id}')
        # f_6 "Number of times the machine has been switched to a partialle matched one between fractions"
        # model.add_constr(sum(s[(p.id, f)] for f in p.getFractions()[:-1]) == f_6[p.id])

    # Constraints
    days_list = list(data.days.values())

    for p in patientsDaily:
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
                        # model.add_constr(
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
            # model.add_constr(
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
                # model.add_constr(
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
                    # model.add_constr(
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
                    # model.add_constr(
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
                        # model.add_constr(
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
                # model.add_constr(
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
            # model.add_constr(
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
                # model.add_constr(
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
                    # model.add_constr(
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
                    # model.add_constr(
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
                # model.add_constr(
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
                # model.add_constr(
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
                    # model.add_constr(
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
            # model.add_constr(
            #     v[(p.id, f)] ==
            #     sum(q[(p.id, m.id, d.id, f)] for d in data.days.values() for m in data.machines.values() if m not in p.getPreferredMachines())
            # )


    for m in data.machines.values():
        for d in data.days.values():
            for w in windowsSet:
                available = data.timeWindows[f"{d.id}_{m.id}_{w}"].capacity - data.timeWindows[f"{d.id}_{m.id}_{w}"].occupation
                available = available if available >= 0 else 0

                constraints.append([
                    [x[(p.id, m.id, d.id, w)] for p in patientsDaily] + 
                    [t[(p.id, m.id, d.id, w)] for p in patientsDaily],

                    [p.getFractionDur() for p in patientsDaily] + 
                    [(p.getFirstFractionDur() - p.getFractionDur()) for p in patientsDaily]
                ])
                rightHandSide.append(available)
                constraint_senses.append("L")
                const_names.append(f'c_9_{m.id}_{d.id}_{w}')
                # constr 9
                # model.add_constr(
                #     sum([(x[(p.id, m.id, d.id, w)] - t[(p.id, m.id, d.id, w)]) * p.getFractionDur() + t[(p.id, m.id, d.id, w)] * p.getFirstFractionDur() for p in patientsDaily]) <= 
                #     available
                # )

    for treatment in data.treatments.values():
        patients_protocol = [p for p in patientsDaily if p.treatmentProtocol.id == treatment.id]
        patients_protocol.sort(key=lambda x: x.targetDay)
        for ind_p in range(len(patients_protocol)-1):
            constraints.append([
                [q[(patients_protocol[ind_p].id, m.id, d.id, 0)] for m in data.machines.values() for d in data.days.values()] + [q[(patients_protocol[ind_p+1].id, m.id, d.id, 0)] for m in data.machines.values() for d in data.days.values()],
                [d.id for m in data.machines.values() for d in data.days.values()] + [-d.id for m in data.machines.values() for d in data.days.values()]
            ])
            rightHandSide.append(0)
            constraint_senses.append("L")
            const_names.append(f'c_10_{treatment.id}_{ind_p}')
            # constr 10
            # model.add_constr(
            #     sum(d.id*sum(q[(patients_protocol[ind_p].id, m.id, d.id, 0)] for m in data.machines.values()) for d in data.days.values()) <=
            #     sum(d.id*sum(q[(patients_protocol[ind_p+1].id, m.id, d.id, 0)] for m in data.machines.values()) for d in data.days.values())
            # )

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


    # Capture the time before solving
    start_time = problem.get_time()

    # Solve the problem
    problem.solve()

    # Capture the time after solving
    end_time = problem.get_time()

    # Compute the elapsed time
    solver_time = end_time - start_time

    status = problem.solution.get_status()
    status_str = problem.solution.get_status_string()
    print(f"Solution status: {status} ({status_str})")

    if status in [1, 101, 102, 105, 107, 109, 111, 113, 116]:
        solution_values = problem.solution.get_values()
        for p in patientsDaily:
            for m in data.machines.values():
                for d in data.days.values():
                    for w in windowsSet:
                        if solution_values[x[(p.id, m.id, d.id, w)]] == 1:
                            for f in p.getFractions():
                                if solution_values[q[(p.id, m.id, d.id, f)]] == 1:
                                    data.timeWindows[f"{d.id}_{m.id}_{w}"].updateOccupation(p.getFractionLength(f))
                                    sol_to_store[(p.id, m.id, d.id, w)] = f

            costFunctions['f_1'][p.id] = solution_values[f_1[p.id]]
            costFunctions['f_2'][p.id] = solution_values[f_2[p.id]]
            costFunctions['f_3'][p.id] = solution_values[f_3[p.id]]
            costFunctions['f_4'][p.id] = solution_values[f_4[p.id]]
            costFunctions['f_5'][p.id] = solution_values[f_5[p.id]]
            costFunctions['f_6'][p.id] = solution_values[f_6[p.id]]
        
        print(f"f_1 sum: {sum(costFunctions['f_1'][p.id] for p in patientsDaily)}")
        print(f"f_2 sum: {sum(costFunctions['f_2'][p.id] for p in patientsDaily)}")
        print(f"f_3 sum: {sum(costFunctions['f_3'][p.id] for p in patientsDaily)}")
        print(f"f_4 sum: {sum(costFunctions['f_4'][p.id] for p in patientsDaily)}")
        print(f"f_5 sum: {sum(costFunctions['f_5'][p.id] for p in patientsDaily)}")
        print(f"f_6 sum: {sum(costFunctions['f_6'][p.id] for p in patientsDaily)}")
        print('---------------------')
        print('Objective: ', problem.solution.get_objective_value())
        print(f'Time: {solver_time:.4f}')
        print('---------------------')

    return data, costFunctions, sol_to_store, status


def solve(args, alphas):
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
        data, costFunctions, sol_to_store, status = solveBatch(patientsDaily, alphas[args.obj], data, getWindowsSet(dataFromFile), costFunctions, sol_to_store, time_limit, args.seed)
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