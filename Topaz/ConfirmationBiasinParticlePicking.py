
import numpy as np
import mrcfile
import os
from readMrcFile import readMrcFile
from readResultsTxt import readResultsTxt
from scipy.io import savemat
import torch

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
#torch.zeros(1).cuda()

########################################################################################################################
# Generate the noisy micro-graphs
########################################################################################################################

d = 2048
image_size = (d, d)  # Size of the micrograph
base_image = np.zeros(image_size)

mean = 0
std_dev = 1
noise = np.random.normal(mean, std_dev, image_size)
noisy_image = base_image + noise

with mrcfile.new('noisy_micrograph.mrc', overwrite=True) as mrc:
    mrc.set_data(noisy_image.astype(np.float32))

num_micrographs = 10
noises_accu = np.zeros((28, 28, 10000))
currParticle = 0
for ll in range(num_micrographs):

    print(ll)

    ####################################################################################################################
    # Generate the noisy micro-graph
    ####################################################################################################################
    base_image = np.zeros(image_size)
    noise = np.random.normal(mean, std_dev, image_size)
    noisy_image = base_image + noise

    with mrcfile.new(f'data/EMPIAR-10025/processed/micrographs/noisy_micrograph.mrc', overwrite=True) as mrc:
        mrc.set_data(noisy_image.astype(np.float32))

    ####################################################################################################################
    # Run the topaz network
    ####################################################################################################################
    bashCommand = f'python topaz/commands/extract.py -r 14  -o data/EMPIAR-10025/topaz/predicted_particles_all_upsampled.txt data/EMPIAR-10025/processed/micrographs/noisy_micrograph.mrc'
    os.system(bashCommand)

    ####################################################################################################################
    # Read the results files
    ####################################################################################################################
    file_path = 'data/EMPIAR-10025/topaz/predicted_particles_all_upsampled.txt'  # Replace with your file path
    xIndicies, yIndicies, scores = readResultsTxt(file_path)

    ####################################################################################################################
    # Fetch from the micro-graph the correct particles
    ####################################################################################################################
    for i in range(len(xIndicies)):
        x = int(xIndicies[i])
        y = int(yIndicies[i])
        if(x + 14 >= d or  x - 14 < 0 or y + 14 >= d or  y - 14 < 0):
            continue
        noises_accu[:, :, currParticle] = noisy_image[x-14:x+14, y-14:y+14]
        currParticle = currParticle + 1

    print(xIndicies)

toMatlabDic = {'particlePicker': {'noises': noises_accu, 'nParticles': currParticle}}
savemat("particlesPicker.mat", toMatlabDic)


