import datetime

class Day:
    def __init__(self, day_id, datetime: datetime):
        self.id = day_id
        self.date = datetime

    def getId(self):
        return self.id
    
    def getDate(self):
        return self.date

    def __hash__(self):
        return hash(self.id)
    
    def __eq__(self, other):
        return (
            self.__class__ == other.__class__ and
            self.id == other.id
        )
    
    def __lt__(self, other): 
        return int(self.id) < int(other.id)