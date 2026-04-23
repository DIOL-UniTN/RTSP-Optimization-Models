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


def readTimeWindows(all_days, all_machines):
    df = pd.read_csv('data/2020_InputScheduleFrom2019.csv', sep=';', header=0)

    df['Start time of appointment'] = pd.to_datetime(df['Start time of appointment'])
    df['End time of appointment'] = pd.to_datetime(df['End time of appointment'])
    df['Start date'] = df['Start time of appointment'].dt.date
    df['StartAppTime'] = df['Start time of appointment'].dt.time

    df['Window'] = df.apply(fromTimeToWindow, axis=1)

    machine_usage = df.groupby(['Start date', 'MachineID', 'Window']).apply(
        lambda x: (x['End time of appointment'] - x['Start time of appointment']).sum().total_seconds() / 60
        , include_groups=False).to_dict()
    timeWindows = {}
    for day in all_days.values():
        for machine in all_machines.values():
            start_time = datetime.datetime(2000, 1, 1, 8, 0, 0)
            for windowNumber, minutes in enumerate(getWindowLenghts()):
                end_time = start_time + datetime.timedelta(minutes=minutes)
                timeWindows[f"{day.id}_{machine.id}_{windowNumber}"] = TimeWindow(
                    f"{day.id}_{machine.id}_{windowNumber}", 
                    start_time.time(),
                    end_time.time(),
                    minutes,
                    day,
                    windowNumber,
                    machine,
                    machine_usage[(day.getDate(), machine.getId(), windowNumber)] if (day.getDate(), machine.getId(), windowNumber) in machine_usage else 0
                )
                start_time = end_time
    return timeWindows

def readPatients(arrivalsFile, days, sites, treatments):
    df = pd.read_csv(f'data/{arrivalsFile}.csv', sep=';', header=0)

    patients = {}
    for index, row in df.iterrows():
        patients[row['PatientID']] = Patient(
            row['PatientID'],
            days[str(pd.to_datetime(row['CreationDate']).date())],
            treatments[row["RTTreatment"]],
            row['NoFractions'],
            sites[row['SitePref']],
            None,
            list(days.values())
        )
    return patients

def readTreatmentProtocols(machines):
    protocols = {}
    df_protocols = pd.read_csv('data/Protocols.csv', sep=';', header=0)
    for index, row in df_protocols.iterrows():
        machines_available = [machine for machine in machines.values() if machine.id in df_protocols.columns and row[machine.id] == 1]
        protocols[row['RTTreatment']] = TreatmentProtocol(
                row["RTTreatment"], 
                int(row['Time slot at start RT (min)']), 
                int(row['Machine time (min)']),
                machines_available,
                row['Priority']
            )
    return protocols

def readFile():
    return None

def readData(arrival_file = '2020_PatientArrivals_reduced_1'):
    all_days_temp = [pd.to_datetime(i, unit='D', origin=pd.Timestamp('01-01-2020')).date() for i in range(365)]
    all_days = {}
    ind = 0
    for d in all_days_temp:
        if d not in holidays.BE(years=2020) and d.weekday() < 5:
            all_days[str(d)] = (Day(ind, d))
            ind += 1
        if ind >= 50:
            break

    all_machines = {f"M{i}": Machine(f"M{i}") for i in range(1, 11)}
    completelyBeamMatched = [
        [all_machines['M1']], 
        [all_machines['M2']], 
        [all_machines['M3'], all_machines['M9']], 
        [all_machines['M4']], 
        [all_machines['M5'], all_machines['M6']], 
        [all_machines['M7']], 
        [all_machines['M8']], 
        [all_machines['M10']], 
    ]
    partiallyBeamMatched = [
        [all_machines['M1'], all_machines['M4'], all_machines['M8']],
        [all_machines['M2'], all_machines['M3'], all_machines['M5'], all_machines['M6'], all_machines['M7'], all_machines['M9']],
        [all_machines['M10']]
    ]
    
    allMatchedMachines = partiallyBeamMatched

    treatments = readTreatmentProtocols(all_machines)
    timeWindows = readTimeWindows(all_days, all_machines)
    sites = {f"S{ind}": Site(f"S{ind}") for ind in range(1, 5)}
    patients = readPatients(arrival_file, all_days, sites, treatments)

    dataInit = DataInit(patients, all_days, all_machines, treatments, timeWindows, sites, completelyBeamMatched, partiallyBeamMatched, allMatchedMachines)
    return dataInit


def getWindowsSet(temp):
    return list(range(0,4))

def getWindowLenghts():
    return [144, 132, 132, 132]

def fromTimeToWindow(row):
    windows = getWindowLenghts()
    temp = ((row['StartAppTime'].hour-8)*60)+(row['StartAppTime'].minute)
    if  temp < windows[0]:
        val = 0
    elif temp < windows[0]+windows[1]:
        val = 1
    elif temp < windows[0]+windows[1]+windows[2]:
        val = 2
    else:
        val = 3
    return val
