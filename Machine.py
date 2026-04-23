class Machine:
    def __init__(self, machine_id):
        self.id = machine_id

    def getId(self):
        return self.id
    
    def __hash__(self):
        return hash(self.id)
    
    def __eq__(self, other):
        return (
            self.__class__ == other.__class__ and
            self.id == other.id
        )
    
    def __lt__(self, other): 
        return int(self.id.replace('M', '')) < int(other.id.replace('M', ''))