import pickle as pk
import numpy as np

class Input:
    def __init__(self, fileName, patientsIdList = None):
        with open(fileName, "rb") as input_file:
            data = pk.load(input_file)

        self.machineEligibility = data['machineEligibility']
        self.machineBeamMatching = data['machineBeamMatching']
        self.patientInfo = data['patientInfo']
        self.machinesCapacity = np.array(data['machinesCapacity'])
        self.timeWindowsQty = data['timeWindowsQty']
        self.patientsQty = data['patientsQty']
        self.machinesQty = data['machinesQty']
        self.patientsGroupedByProtocol = data['patientsGroupedByProtocol']
        self.daysQty = data['daysQty']
        if patientsIdList != None:
            self.patientsIdList = patientsIdList
        else:
            self.patientsIdList = [el for el in range(data['patientsQty'])]