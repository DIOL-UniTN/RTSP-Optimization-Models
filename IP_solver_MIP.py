import argparse
from mip import *
#from readData import readFile, readData, getWindowsSet
from readGeneratedData import readFile, readData, getWindowsSet

parser = argparse.ArgumentParser(description='Solve different instances of RTSP')

parser.add_argument('-f', dest='instance_file', action='store',
                    help='File of instance to solve', default='data/avg16_2windows/problem_instance_v2_0.csv')

args = parser.parse_args()

def solve():
    # solver = pywraplp.Solver.CreateSolver('CPLEX_MIP')
    # solver.SetTimeLimit(3600000)
    model = Model(solver_name=GRB)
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
                    x[(p.id, m.id, d.id, w)] = model.add_var(name=f"x_{p.id}_{m.id}_{d.id}_{w}", var_type=BINARY)
                    t[(p.id, m.id, d.id, w)] = model.add_var(name=f"t_{p.id}_{m.id}_{d.id}_{w}", var_type=BINARY)
                for f in p.getFractions():
                    q[(p.id, m.id, d.id, f)] = model.add_var(name=f"q_{p.id}_{m.id}_{d.id}_{f}", var_type=BINARY)

    for p in data.patients.values():
        f_1[p.id] = model.add_var(name=f"f_1_{p.id}", var_type=INTEGER, lb=0, ub=mip.INF)
        f_2[p.id] = model.add_var(name=f"f_2_{p.id}", var_type=INTEGER, lb=0, ub=mip.INF)
        f_3[p.id] = model.add_var(name=f"f_3_{p.id}", var_type=INTEGER, lb=0, ub=mip.INF)
        f_4[p.id] = model.add_var(name=f"f_4_{p.id}", var_type=INTEGER, lb=0, ub=mip.INF)
        f_5[p.id] = model.add_var(name=f"f_5_{p.id}", var_type=INTEGER, lb=0, ub=mip.INF)
        f_6[p.id] = model.add_var(name=f"f_6_{p.id}", var_type=INTEGER, lb=0, ub=mip.INF)
        for d in data.days.values():
            z[(p.id, d.id)] = model.add_var(name=f"z_{p.id}_{d.id}", var_type=BINARY)
            u[(p.id, d.id)] = model.add_var(name=f"u_{p.id}_{d.id}", var_type=INTEGER, lb=0, ub=getWindowsSet(dataFromFile)[-1])
            for w in getWindowsSet(dataFromFile):
                y[(p.id, d.id, w)] = model.add_var(name=f"y_{p.id}_{d.id}_{w}", var_type=BINARY)
        for f in p.getFractions()[:-1]:
            v[(p.id, f)] = model.add_var(name=f"v_{p.id}_{f}", var_type=BINARY)
            s[(p.id, f)] = model.add_var(name=f"s_{p.id}_{f}", var_type=BINARY)
        v[(p.id, p.getFractions()[-1])] = model.add_var(name=f"v_{p.id}_{p.getFractions()[-1]}", var_type=BINARY)
    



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

    # Constraints
    days_list = list(data.days.values())

    for p in data.patients.values():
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

    model.objective = minimize(sum(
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


if __name__ == "__main__":
    solve()