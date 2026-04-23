from typing import List
from Machine import Machine

class TreatmentProtocol:
    def __init__(self, protocol_id, duration_first: int, duration: int, allowedMachines: List[Machine], preferredMachines: List[Machine], priority):
        self.id = protocol_id
        self.durationFirst = duration_first
        self.duration = duration
        self.priority = priority
        self.allowedMachines = allowedMachines
        self.preferredMachines = preferredMachines

    def getPriorityWeight(self):
        weights = [10, 3, 1]
        return weights[self.priority-1]
