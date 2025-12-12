
import numpy as np
import mat73
import mrcfile

########################################################################################################################
# Load the unlabeledParticles.mat output of the MATLAB running
########################################################################################################################
mat = mat73.loadmat('unlabeledParticles.mat')

########################################################################################################################
# Write the output to unlabeledParticles.mrcs
########################################################################################################################
with mrcfile.new('unlabeledParticles.mrcs', overwrite=True) as mrc:
    mrc.set_data(np.float16(mat['particles2D']))