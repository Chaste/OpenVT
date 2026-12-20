from multiprocessing.pool import Pool
import os

end_time = 10000

vertex_time_scale = 0.285 # (100,10)
vertex_time_scale = 0.325 # (100, 5)
vertex_time_scale = 0.35 # (100, 1)

# # base_runner = f"/home/chaste/build/projects/OpenVtMonolayer/test/TestMonolayerGrowth1dExamples -p_quadratic_spring_stiffness {p_quadratic_spring_stiffness}"
base_runner = f"/home/chaste/build/projects/OpenVT/test/TestMonolayerGrowth1dExamples -vertex_time_scale {vertex_time_scale}"

# linear_scale = 18.2816648

# # base_runner = f"/home/chaste/build/projects/OpenVtMonolayer/test/TestMonolayerGrowth1dExamples -p_quadratic_spring_stiffness {p_quadratic_spring_stiffness}"
# base_runner = f"/home/chaste/build/projects/OpenVT/test/TestMonolayerGrowth1dExamples -linear_scale {linear_scale}"



model_runner = base_runner

print(model_runner)
os.system(model_runner)

# improt the results file and plot the results
# results are in file:
# file = "/Users/dger0683/ChasteWorkspace/chaste_output_V2/Test02MonlayerGrowthGrowth1d/Vertex/HomogeneousChain/results_from_time_0/cellcentrelocations.dat"
