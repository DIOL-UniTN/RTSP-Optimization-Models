"""Project-level constants shared by the public CLI."""

OBJECTIVE_WEIGHTS = {
    1: {
        "alpha_1": 50,
        "alpha_2": 100,
        "alpha_3": 1,
        "alpha_4": 0,
        "alpha_5": 10,
        "alpha_6": 10,
    },
    2: {
        "alpha_1": 50,
        "alpha_2": 100,
        "alpha_3": 1,
        "alpha_4": 1,
        "alpha_5": 0,
        "alpha_6": 0,
    },
    3: {
        "alpha_1": 100,
        "alpha_2": 0,
        "alpha_3": 1,
        "alpha_4": 0,
        "alpha_5": 10,
        "alpha_6": 0,
    },
    4: {
        "alpha_1": 100,
        "alpha_2": 0,
        "alpha_3": 1,
        "alpha_4": 5,
        "alpha_5": 10,
        "alpha_6": 10,
    },
}

DEFAULT_RESULT_FIELDS = [
    "obj",
    "code",
    "instance",
    "time to optimum",
    "time to feasible",
    "objective",
    "solver status",
    "f1",
    "f2",
    "f3",
    "f4",
    "f5",
    "f6",
    "memory used",
    "seed",
    "fileName",
]
