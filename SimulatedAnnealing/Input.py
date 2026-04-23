import pickle as pk

class Input:
    def __init__(self, fileName):
        with open(fileName, "rb") as input_file:
            data = pk.load(input_file)

        self.machineEligibility = data['machineEligibility']
        self.machineBeamMatching = data['machineBeamMatching']
        self.patientInfo = data['patientInfo']
        self.machinesCapacity = data['machinesCapacity']
        self.timeWindowsQty = data['timeWindowsQty']
        self.patientsQty = data['patientsQty']
        self.machinesQty = data['machinesQty']
        self.patientsGroupedByProtocol = data['patientsGroupedByProtocol']