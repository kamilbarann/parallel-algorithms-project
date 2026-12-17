import math

# wstępne wartości, do potwierdzenia na konsultacji
# przejście BKT: beta ~ 1.12

LATTICE_SIZES = [128, 256, 512, 1024]
BETAS = [0.4, 1, 4]

# termalizacja: dojście do równowagi i czas na strojenie delty, bez pomiarów
THERM_SWEEPS = 2000
MEASURE_SWEEPS = 5000
MEASURE_EVERY = 10

# wartość startowa arbitralna (ok. 57°), strojenie i tak ją poprawi
DELTA_INIT = 1.0
DELTA_MAX = math.pi
TARGET_ACCEPTANCE = 0.4
TUNE_EVERY = 50
# akceptacja powyżej celu -> delta *= TUNE_FACTOR, poniżej -> delta /= TUNE_FACTOR
TUNE_FACTOR = 1.1

# skalowanie na największej siatce, L musi być podzielne przez każdą liczbę procesów
SCALING_L = LATTICE_SIZES[-1] # zobaczyć, który się liczy w miare sensownie na aresie w max dzień!!!
SCALING_SWEEPS = 1000
SCALING_BETA = 1.1 
# PROCESSES = [1, 2, 4, 5, 10, 20, 25] zmienić to, bo musi się dzielić przez 1
REPEATS = 3

SEED_IDX = 12345
SEED_ACC = 999
