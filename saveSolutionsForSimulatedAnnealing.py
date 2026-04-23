import pickle

with open('solutions/heuristic_BF.pickle', 'rb') as handle:
    results = pickle.load(handle)

for (obj, gen, instance, seed), sol in results.items():
    with open(f'SimulatedAnnealing/solutions/BestFit/{gen}_{instance}_obj_{obj}.pickle', 'wb') as handle:
        pickle.dump(sol, handle, protocol=pickle.HIGHEST_PROTOCOL)

with open('solutions/heuristic_FF.pickle', 'rb') as handle:
    results = pickle.load(handle)

for (obj, gen, instance, seed), sol in results.items():
    with open(f'SimulatedAnnealing/solutions/FirstFit/{gen}_{instance}_obj_{obj}.pickle', 'wb') as handle:
        pickle.dump(sol, handle, protocol=pickle.HIGHEST_PROTOCOL)