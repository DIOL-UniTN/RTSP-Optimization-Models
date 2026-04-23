from TreatmentProtocol import TreatmentProtocol
from Appointment import Appointment
from TimeWindow import TimeWindow
from Site import Site
from typing import List
import copy


class Patient:
    def __init__(self, patient_id, arrivalDay, treatmentProtocol: TreatmentProtocol, fractionsNumber, sitePref: Site, twPref: int, allowedDays, minimumDay = 0, targetDay = 7):
        self.id = patient_id
        self.arrivalDay = arrivalDay
        self.treatmentProtocol = treatmentProtocol
        self.appointments = []
        self.scheduled = False
        self.fractionsNumber = fractionsNumber
        self.sitePref = sitePref
        self.twPref = twPref
        self.allowedDays = allowedDays
        self.minimumDay = minimumDay
        self.targetDay = targetDay

    def addAppointment(self, appointment: Appointment):
        self.appointments.append(appointment)
        if len(self.appointments) == self.fractionsNumber:
            self.scheduled = True

    def getPreferredTimeWindow(self):
        return self.twPref

    def getFractions(self):
        return range(self.fractionsNumber)
    
    def getFractionsNumber(self):
        return self.fractionsNumber
    
    def getPriorityWeight(self):
        return self.treatmentProtocol.getPriorityWeight()
    
    def getAllowedMachines(self):
        return self.treatmentProtocol.allowedMachines
    
    def getOrderedAllowedMachines(self, matchedMachines = None):
        allMach = copy.deepcopy(self.treatmentProtocol.preferredMachines)
        result = []
        for m in self.treatmentProtocol.allowedMachines:
            if m not in allMach:
                allMach.append(m)
        if matchedMachines is not None:
            for m in allMach:
                if m in matchedMachines:
                    result.append(m)
            
        return result
    
    def getPreferredMachines(self):
        return self.treatmentProtocol.preferredMachines
    
    def getFirstFractionDur(self):
        return self.treatmentProtocol.durationFirst
    
    def getFractionDur(self):
        return self.treatmentProtocol.duration

    def getFractionLength(self, f):
        if f == 0:
            return self.getFirstFractionDur()
        else:
            return self.getFractionDur()

    def getAllowedDaysIndexes(self):
        return [d.id for d in self.allowedDays]