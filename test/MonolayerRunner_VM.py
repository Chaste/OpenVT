from multiprocessing.pool import Pool
import os
import time

end_time = 5000
# base_runner = f"/home/chaste/build/projects/OpenVT/test/Test02MonolayerGrowth_VT -end_time {end_time}"
base_runner = f"/home/chaste/build/projects/OpenVT/test/Test02MonolayerGrowth_VM -end_time {end_time}"

# base_runner = f"/Users/dger0683/ChasteWorkspace/chaste_build_V2/projects/OpenVT/test/Test02MonolayerGrowth -end_time {end_time}"

cut_off_length = 2.0


# possible sensitive: gamma = 0.3, seed = 33
# possible sensitive: gamma = 0.05*5, seed = 5


# dt = 0.005
# # sample_rate = 0.75/dt
# sample_rate = 2.5/dt
# seed = 16.5

# beta_ind = 0
# beta_parameter = 0.0 #0.971458
# gamma_ind = 0
# gamma_parameter = 0.33 #0.677817
# # # force_law = "linear" # "log"; # "quadratic"; # "linear";

# output_name = f"PrettyPlots/Monolayer_VM_tmp_4/"

# model_runner = base_runner + f" -dt {dt} -cut_off_length {cut_off_length} -p_beta {beta_parameter} -p_gamma {gamma_parameter} -output_name {output_name} -sample_rate {sample_rate} -random_seed {seed}"

# print(model_runner)
# os.system(model_runner)





# ------------------------------------------------------------------------------

# def run_simulation(params):
#     index, beta_parameter, gamma_parameter = params
    
#     force_law = "quadratic" # "log"; # "quadratic"; # "linear";

#     output_name = f"100Runs/VM_2/Monolayer_VM_{index}/"
#     sample_rate = 1.0 * 0.25/0.005

#     model_runner = base_runner + f" -dt {0.005} -p_force_law {force_law} -cut_off_length {cut_off_length} -p_beta {beta_parameter} -p_gamma {gamma_parameter} -output_name {output_name} -sample_rate {sample_rate} -random_seed {index + 100.0}"

#     print(model_runner)
#     os.system(model_runner)
# # ------------------------------------------------------------------------------

# # numbers_left = [19, 20, 21, 22, 27, 47, 63, 65, 79, 87, 90]
# # numbers_left = [21, 29, 71, 5, 99]

# tasks = []
# beta_parameter =  -1.0
# gamma_parameter = -1.0

# # time how long it takes to run a single simulation
# start_time = time.time()
# for index in range(0, 100, 1):
#     # if index in numbers_left:
#     tasks.append((index, beta_parameter, gamma_parameter))

# if __name__ == '__main__':
#     with Pool(processes=6) as pool:
#         pool.map(run_simulation, tasks)

# end_time = time.time()
# print(f"Total time taken to run 100 simulations: {end_time - start_time} seconds")

# ------------------------------------------------------------------------------




# # ------------------------------------------------------------------------------
# # This code block is to run simulations in parallel
# # ------------------------------------------------------------------------------
# def run_simulation(params):
#     beta_ind, beta_parameter, gamma_ind, gamma_parameter = params
    
#     output_name = f"Final_Time/VM_10/MonolayerGrowth_Beta{beta_ind}_Gamma{gamma_ind}_EndTime{end_time}"
#     force_law = "linear"
#     sample_rate = 1.25 / 0.005
#     model_runner = base_runner + f" -dt {0.005} -p_force_law {force_law} -cut_off_length {cut_off_length} -p_beta {beta_parameter} -p_gamma {gamma_parameter} -output_name {output_name} -sample_rate {sample_rate} -random_seed {beta_ind + gamma_ind}"

#     print(model_runner)
#     os.system(model_runner)
#     print(f"Completed Params Beta={beta_ind}, Gamma={gamma_ind}")



# gamma_disc = 0.05
# beta_disc  = 0.05

# beta_vect =  [i * beta_disc for i in range(int (1.0/beta_disc))]
# gamma_vect = [i * gamma_disc for i in range(int (1.0/gamma_disc))]



# tasks = []
# # for beta_ind, beta_parameter in enumerate(beta_vect):
# #     if beta_ind > 0:
# #         tasks.append((beta_ind, beta_parameter, 0, 0.0))


# for gamma_ind, gamma_parameter in enumerate(gamma_vect):
#     if gamma_ind > 0:
#         tasks.append((0, 0.0, gamma_ind, gamma_parameter))

# if __name__ == '__main__':
#     with Pool(processes=5) as pool:
#         pool.map(run_simulation, tasks)
# # ------------------------------------------------------------------------------






# ------------------------------------------------------------------------------
# This code block is to run simulations in parallel
# ------------------------------------------------------------------------------
def run_simulation(params):
    beta_ind, beta_parameter, gamma_ind, gamma_parameter = params
    
    output_name = f"Final_Time_3/VM_6/MonolayerGrowth_Beta{beta_parameter:.5f}_Gamma{gamma_parameter:.5f}_EndTime{end_time}"
    force_law = "linear"
    dt = 0.005
    sample_rate = 1.25 / dt

    random_seed = beta_ind + gamma_ind + 20.0 
    model_runner = base_runner + f" -dt {dt} -p_force_law {force_law} -cut_off_length {cut_off_length} -p_beta {beta_parameter} -p_gamma {gamma_parameter} -output_name {output_name} -sample_rate {sample_rate} -random_seed {random_seed}"

    print(model_runner)
    os.system(model_runner)
    print(f"Completed Params Beta={beta_parameter:.5f}, Gamma={gamma_parameter:.5f}")


tasks = []

# gamma_vect = [0.3225, 0.325, 0.3275, 0.3325, 0.335]
# gamma_vect = [
#     value
#     for group in [
#         [i / 100 for i in range(10, 70, 10)],
#         # # [i / 1000 for i in range(200, 300, 20)],
#         # [i / 1000 for i in range(200, 800, 20)],
#         # [i / 10 for i in range(8, 10, 1)],
#     ]
#     for value in group
# ]
# gamma_vect = [0.5, 0.55, 0.625, 0.65]
# gamma_vect = [0.6, 0.625, 0.65]

# for gamma_ind, gamma_parameter in enumerate(gamma_vect):
#     tasks.append((0, 0.0, gamma_ind, gamma_parameter))



# beta_vect = [
#     value
#     for group in [
#         [i / 100 for i in range(5, 60, 5)],
#         [i / 1000 for i in range(600, 900, 25)],
#         [i / 1000 for i in range(900, 995, 5)],
#     ]
#     for value in group
# ]
beta_vect = [0.95, 0.92, 0.55]

for beta_ind, beta_parameter in enumerate(beta_vect):
    tasks.append((beta_ind, beta_parameter, 0, 0.0))

if __name__ == '__main__':
    batch_size = 6
    for i in range(0, len(tasks), batch_size):
        batch = tasks[i:i + batch_size]
        with Pool(processes=batch_size) as pool:
            pool.map(run_simulation, batch)
# ------------------------------------------------------------------------------
