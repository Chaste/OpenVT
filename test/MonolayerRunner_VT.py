from multiprocessing.pool import Pool
import os
import time

end_time = 5000
# base_runner = f"/home/chaste/build/projects/OpenVT/test/Test02MonolayerGrowth_VT -end_time {end_time}"
base_runner = f"/home/chaste/build/projects/OpenVT/test/Test02MonolayerGrowth_VT -end_time {end_time}"

# base_runner = f"/Users/dger0683/ChasteWorkspace/chaste_build_V2/projects/OpenVT/test/Test02MonolayerGrowth -end_time {end_time}"
sample_rate = 5*200
sample_rate = 5*200
cut_off_length = 4.0





# sample_rate = 5/0.005
# beta_ind = 0
# beta_parameter = 0.999999 #0.971458
# gamma_ind = 0
# gamma_parameter = 0.0 #0.677817
# # sample_rate = 0.25/0.002
# index = 0

# force_law = "linear" # "log"; # "quadratic"; # "linear";

# output_name = f"VT_Tests/Monolayer_VT_beta_{beta_parameter:.7f}_gamma_{gamma_parameter:.6f}/"

# model_runner = base_runner + f" -p_force_law {force_law} -cut_off_length {cut_off_length} -p_beta {beta_parameter} -p_gamma {gamma_parameter} -output_name {output_name} -sample_rate {sample_rate} -random_seed {0}"

# print(model_runner)
# os.system(model_runner)





# # # ------------------------------------------------------------------------------
# def run_simulation(params):
#     index, beta_parameter, gamma_parameter = params
    
#     force_law = "linear" # "log"; # "quadratic"; # "linear";

#     output_name = f"100Runs/VT/Monolayer_VT_{index}/"

#     model_runner = base_runner + f" -p_force_law {force_law} -cut_off_length {cut_off_length} -p_beta {beta_parameter} -p_gamma {gamma_parameter} -output_name {output_name} -sample_rate {sample_rate} -random_seed {index + 100}"

#     print(model_runner)
#     os.system(model_runner)
# # # ------------------------------------------------------------------------------

# tasks = []
# beta_parameter = 0.0
# gamma_parameter = 0.0
# sample_rate = 1.0 * 0.25/0.005
# # sample_rate = 100

# numbers_left = [6, 22, 45, 41, 95, 91]

# # time how long it takes to run a single simulation
# start_time = time.time()
# for index in range(0, 100, 1):
#     if index in numbers_left:
#         tasks.append((index, beta_parameter, gamma_parameter))

# if __name__ == '__main__':
#     with Pool(processes=8) as pool:
#         pool.map(run_simulation, tasks)

# end_time = time.time()
# print(f"Total time taken to run 100 simulations: {end_time - start_time} seconds")

# # # ------------------------------------------------------------------------------



# ------------------------------------------------------------------------------
# This code block is to run simulations in parallel
# ------------------------------------------------------------------------------
def run_simulation(params):
    beta_ind, beta_parameter, gamma_ind, gamma_parameter = params

    sample_rate = 1.25 / 0.005

    output_name = f"Final_Time/VT_7/MonolayerGrowth_Beta{beta_parameter:.5f}_Gamma{gamma_parameter:.5f}_EndTime{end_time}"
    force_law = "linear"

    model_runner = base_runner + f" -p_force_law {force_law} -cut_off_length {cut_off_length} -p_beta {beta_parameter} -p_gamma {gamma_parameter} -output_name {output_name} -sample_rate {sample_rate} -random_seed {100.0 + beta_ind + gamma_ind}"

    print(model_runner)
    os.system(model_runner)
    print(f"Completed simulation for Beta: {beta_parameter:.5f}, Gamma: {gamma_parameter:.5f}")

# gamma_vect = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]

beta_vect = [
    value
    for group in [
        [0.999999],
        # [i / 1000 for i in range(700, 900, 25)],
        # [i / 1000 for i in range(900, 1000, 10)],
    ]
    for value in group
]

tasks = []
for beta_ind, beta_parameter in enumerate(beta_vect):
        # if beta_ind in numbers_left:
        tasks.append((beta_ind, beta_parameter, 0, 0.0))


# for gamma_ind, gamma_parameter in enumerate(gamma_vect):
#         # if gamma_ind in numbers_left:
#         tasks.append((0, 0.0, gamma_ind, gamma_parameter))

if __name__ == '__main__':
    batch_size = 7
    for i in range(0, len(tasks), batch_size):
        batch = tasks[i:i + batch_size]
        with Pool(processes=batch_size) as pool:
            pool.map(run_simulation, batch)
# ------------------------------------------------------------------------------

