from Site import Site
from DataInit import DataInit
from TreatmentProtocol import TreatmentProtocol
from Patient import Patient
import pandas as pd
import holidays
from Day import Day
from Machine import Machine
from TimeWindow import TimeWindow
import datetime

def readTimeWindows(all_days, all_machines, dataFromFile):
    timeWindows = {}
    for day in all_days.values():
        for machine in all_machines.values():
            start_time = datetime.datetime(2000, 1, 1, 8, 0, 0)
            for windowNumber, minutes in enumerate(dataFromFile['window_length']):
                end_time = start_time + datetime.timedelta(minutes=minutes)
                timeWindows[f"{day.id}_{machine.id}_{windowNumber}"] = TimeWindow(
                    f"{day.id}_{machine.id}_{windowNumber}", 
                    start_time.time(),
                    end_time.time(),
                    minutes,
                    day,
                    windowNumber,
                    machine,
                    dataFromFile['occupied_timeslots_machines'][int(machine.id.replace('M', ''))-1][day.id][windowNumber]
                )
                start_time = end_time
    return timeWindows

def readPatients(days, sites, treatments, dataFromFile):
    patients = {}
    for index in range(dataFromFile['number_patients']):
        patients[index] = Patient(
            index,
            list(days)[0],
            treatments[f"Protocol{dataFromFile['protocol_ind_patient'][index]}"],
            dataFromFile['number_fractions_protocol'][dataFromFile['protocol_ind_patient'][index]-1],
            None,
            dataFromFile['window_preference_patient'][index]-1 if dataFromFile['window_preference_patient'][index] != 'None' else None,
            [list(days.values())[ind-1] for ind in dataFromFile['allowed_start_weekdays_protocol'][dataFromFile['protocol_ind_patient'][index]-1]],
            dataFromFile['day_min_patient'][index]-1,
            dataFromFile['target_days_patient'][index]-1
            #dataFromFile['day_min_patient'][index]+dataFromFile['target_days_patient'][index]-1
        )
    return patients

def readTreatmentProtocols(machines, dataFromFile):
    protocols = {}

    for index in range(dataFromFile['number_protocols']):
        machines_allowed = [machines[f'M{ind_m}'] for ind_m in dataFromFile['allowed_machines_protocol'][index]]
        machines_preferred = [machines[f'M{ind_m}'] for ind_m in dataFromFile['preferred_machines_protocol'][index]]
        protocols[f'Protocol{index+1}'] = TreatmentProtocol(
                f'Protocol{index+1}', 
                dataFromFile['durations_first_fraction_protocol'][index], 
                dataFromFile['durations_remaining_fractions_protocol'][index], 
                machines_allowed,
                machines_preferred,
                dataFromFile['protocol_priority'][index]
            )
    return protocols

def readData(fileName):
    dataFromFile = readFile(fileName)
    all_days_temp = [pd.to_datetime(i, unit='D', origin=pd.Timestamp('01-01-2020')).date() for i in range(365)]
    all_days = {}
    ind = 0
    for d in all_days_temp:
        if d not in holidays.BE(years=2020) and d.weekday() < 5:
            all_days[str(d)] = (Day(ind, d))
            ind += 1
        if ind >= dataFromFile['number_weekdays']:
            break

    all_machines = {f"M{i}": Machine(f"M{i}") for i in range(1, dataFromFile['number_machines']+1)}

    completelyBeamMatched = []
    for i, item in enumerate(dataFromFile['completely_matched_machines']):
        matched = [all_machines[f'M{i+1}']]
        for k in item:
            matched.append(all_machines[f'M{k}'])
        matched.sort()
        completelyBeamMatched.append(matched)


    partiallyBeamMatched = []
    for i, item in enumerate(dataFromFile['partially_matched_machines']):
        matched = [all_machines[f'M{i+1}']]
        for k in item:
            matched.append(all_machines[f'M{k}'])
        matched.sort()
        partiallyBeamMatched.append(matched)


    allMatchedMachines = []
    for ind in range(len(all_machines)):
        temp = set(partiallyBeamMatched[ind])
        for m in completelyBeamMatched[ind]:
            temp.add(m)
        temp = list(temp)
        temp.sort()
        allMatchedMachines.append(temp)

    '''
            for c_m in c_bm:
                if c_m in p_bm:
                    temp = set(p_bm)
                    for m_to_add in c_bm:
                        temp.add(m_to_add)
                    temp = list(temp)
                    temp.sort()
                    allMatchedMachines.append(temp)
                    break
    '''
    
    allMatchedMachines = list(map(list, set(map(tuple, allMatchedMachines))))
    for machines in allMatchedMachines:
        machines.sort()
    allMatchedMachines.sort(key=lambda x: len(x), reverse=True)

    completelyBeamMatched = list(map(list, set(map(tuple, completelyBeamMatched))))
    completelyBeamMatched.sort(key=lambda x: len(x), reverse=True)

    partiallyBeamMatched = list(map(list, set(map(tuple, partiallyBeamMatched))))
    partiallyBeamMatched.sort(key=lambda x: len(x), reverse=True)
                    
    
    treatments = readTreatmentProtocols(all_machines, dataFromFile)
    timeWindows = readTimeWindows(all_days, all_machines, dataFromFile)
    patients = readPatients(all_days, [], treatments, dataFromFile)

    dataInit = DataInit(patients, all_days, all_machines, treatments, timeWindows, [], completelyBeamMatched, partiallyBeamMatched, allMatchedMachines)
    return dataInit


def getWindowsSet(dataFromFile):
    return list(range(dataFromFile['number_windows']))

def getWindowLenghts(dataFromFile):
    return dataFromFile['window_length']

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