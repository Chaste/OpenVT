from multiprocessing.pool import Pool
import os
import time



end_time = 1000

base_runner = f"/home/chaste/build/cell_based/test/TestRunningDifferentialAdhesionSimulationsTutorial"

model_runner = base_runner

print(model_runner)
os.system(model_runner)