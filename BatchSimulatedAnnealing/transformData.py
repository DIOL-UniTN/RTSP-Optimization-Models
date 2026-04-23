import pickle as pk
import numpy as np

def main(lambdaValue, windowNum, instance):#, heuristicSolution):
    filePath = f'data/avg{lambdaValue}_{windowNum}windows/problem_instance_v2_{instance}.csv'
    dataFromFile = readFile(filePath)
    data = buildInput(dataFromFile)
    #solution = buildSolutionFromHeuristic(heuristicSolution)
    fileName = f"{lambdaValue}_{windowNum}_{instance}"

    with open(f'BatchSimulatedAnnealing/data/{lambdaValue}_{windowNum}/{fileName}.pickle', 'wb') as handle:
        pk.dump(data, handle, protocol=pk.HIGHEST_PROTOCOL)
    # with open(f'BatchSimulatedAnnealing/solutions/{fileName}.pickle', 'wb') as handle:
    #     pk.dump(solution, handle, protocol=pk.HIGHEST_PROTOCOL)


def buildInput(dataFromFile):
    data = {
        'machineEligibility': None,
        'machineBeamMatching': None,
        'patientInfo': None,
        'machinesCapacity': None,
        'timeWindowsQty': None,
        'patientsQty': None,
        'machinesQty': None,
        'patientsGroupedByProtocol': None,
        'daysQty': None
    }
    weights = [10, 3, 1]
    days_num = dataFromFile['number_weekdays']
    machines_num = dataFromFile['number_machines']
    windows_num = dataFromFile['number_windows']
    data['machineEligibility'] = np.zeros((dataFromFile['number_patients'], machines_num))
    data['machineBeamMatching'] = np.zeros((machines_num, machines_num))

    orderedProtocol = list(range(dataFromFile['number_protocols']))
    orderedProtocol.sort(key=lambda protocolId: dataFromFile['protocol_priority'][protocolId])
    data['patientsGroupedByProtocol'] = {i: [] for i in orderedProtocol}

    data['patientInfo'] = [None for i in range(dataFromFile['number_patients'])]

    for patientId in range(dataFromFile['number_patients']):
        protocolId = dataFromFile['protocol_ind_patient'][patientId]-1

        data['patientsGroupedByProtocol'][protocolId].append(patientId)

        for allowedInd in dataFromFile['allowed_machines_protocol'][protocolId]:
            data['machineEligibility'][patientId][allowedInd-1] = 1

        for preferredInd in dataFromFile['preferred_machines_protocol'][protocolId]:
            data['machineEligibility'][patientId][preferredInd-1] = 2

        for machineId in range(machines_num):
            data['machineBeamMatching'][machineId][machineId] = 2

            for partialInd in dataFromFile['partially_matched_machines'][machineId]:
                data['machineBeamMatching'][machineId][partialInd-1] = 1
            for completeInd in dataFromFile['completely_matched_machines'][machineId]:
                data['machineBeamMatching'][machineId][completeInd-1] = 2            

        data['patientInfo'][patientId] = {
            'cost': weights[dataFromFile['protocol_priority'][protocolId]-1],
            'dMin': dataFromFile['day_min_patient'][patientId]-1,
            'dTarget': dataFromFile['target_days_patient'][patientId]-1,
            'twPref': dataFromFile['window_preference_patient'][patientId]-1 if dataFromFile['window_preference_patient'][patientId] != 'None' else None,
            'numFractions': dataFromFile['number_fractions_protocol'][protocolId],
            'allowedDays': [int(day+1 in dataFromFile['allowed_start_weekdays_protocol'][protocolId]) for day in range(days_num)],
            'priority': dataFromFile['protocol_priority'][protocolId],
            'fractionsDuration': [dataFromFile['durations_first_fraction_protocol'][protocolId]] + [dataFromFile['durations_remaining_fractions_protocol'][protocolId] for _ in range(dataFromFile['number_fractions_protocol'][protocolId] - 1)]
        }

    data['machinesCapacity'] = np.zeros((days_num, machines_num*windows_num))
    for dayId in range(days_num):
        for machineId in range(machines_num):
            for windowId in range(windows_num):
                data['machinesCapacity'][dayId][(machineId*windows_num)+windowId] = dataFromFile['window_length'][windowId] - dataFromFile['occupied_timeslots_machines'][machineId][dayId][windowId]

    data['timeWindowsQty'] = dataFromFile['number_windows']
    data['patientsQty'] = dataFromFile['number_patients']
    data['machinesQty'] = dataFromFile['number_machines']
    data['daysQty'] = dataFromFile['number_weekdays']

    for protocolId in orderedProtocol:
        data['patientsGroupedByProtocol'][protocolId].sort(key=lambda patientId: data['patientInfo'][patientId]['dTarget'])
    
    return data

def readFile(fileName):
    # Open the file in read mode
    data = {}
    with open(fileName, 'r') as file:
        # Read each line in the file
        for line in file:
            new_line = line.replace(' ', '').replace(';','').strip()
            if new_line.startswith('%') or len(new_line) == 0 or new_line.isspace():
                continue
            key = new_line.split('=')[0]
            value = new_line.split('=')[1]
            if value.startswith('['):
                value = eval(value.replace('{', '[').replace('}', ']').replace(',]', ']'))
            else:
                value = int(value)
            data[key] = value

    return data

def buildSolutionFromHeuristic(heuristicSolution, numberDays, numberPatients, numWindows):
    solution = {
        'patientAppointments': None,
        'startDays': None
    }
    #  assignment[(fraction, id_patient)] = (best_window, best_machine, best_day, patient.getFractionLength(fraction))
    solution['patientAppointments'] = [[[None, None] for k in range(numberPatients)] for i in range(numberDays)]
    solution['startDays'] = [None for k in range(numberPatients)]
    for (patientId, fraction), (windowId, machineId, dayId, duration) in heuristicSolution.items():
        solution['patientAppointments'][dayId][patientId] = [(machineId*numWindows)+windowId, duration]
        if fraction == 0:
            solution['startDays'][patientId] = dayId

    return solution

if __name__ == '__main__':
    for lambdaValue in [16,18]:
        for window in [2,4]:
            for instance in range(20):
                main(lambdaValue, window, instance)