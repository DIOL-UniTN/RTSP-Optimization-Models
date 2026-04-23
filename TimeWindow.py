from datetime import timedelta

class TimeWindow:
    def __init__(self, tw_id, start_time, end_time, capacity, day, number, machine, occupation = 0):
        self.id = tw_id
        self.number = number
        self.start_time = start_time
        self.end_time = end_time
        self.capacity = capacity
        self.occupation = occupation
        self.day = day
        self.machine = machine
        self.appointments = []

    def getTimeDeltaMinutes(self):
        delta = timedelta(
            hours=self.end_time.hour-self.start_time.hour,
            minutes=self.end_time.minute-self.start_time.minute,
            seconds=self.end_time.second-self.start_time.second,
            microseconds=self.end_time.microsecond-self.start_time.microsecond
        )
        return delta.total_seconds() // 60

    def addAppointment(self, appointment):
        self.appointments.append(appointment)
        self.occupation += appointment.duration

    def getAvailableMinutes(self):
        available = self.capacity - self.occupation
        #available = available if available > 0 else 0
        if available < 0:
            raise ValueError()

        return available
    
    def updateOccupation(self, minutesToAdd):
        self.occupation += minutesToAdd