import pytest
import numpy as np
from ionicluster import IOUtils

def test_list_paths_dirs(pytestconfig):
	utils = IOUtils(str(pytestconfig.rootpath / 'paper_examples/infRETIS/chi_0.01_nion_72_cac_OP/load'))

	dirs = utils.list_paths_dirs()

	assert dirs == ['0', '1']


def test_list_trj(pytestconfig):
	utils = IOUtils(str(pytestconfig.rootpath / 'paper_examples/infRETIS/chi_0.01_nion_72_cac_OP/load/0/accepted'))

	trjs = utils.list_trjs()

	assert trjs == ['000_230547_2209_trajB.lammpstrj', 'second.lammpstrj']


def test_find_valid_frames(pytestconfig):
	utils = IOUtils(str(pytestconfig.rootpath / 'paper_examples/infRETIS/chi_0.01_nion_72_cac_OP/load'))

	valid_frames, path_len = utils.find_valid_frames('0')

	assert (np.str_('000_230547_2209_trajB.lammpstrj'), np.str_('79')) in valid_frames
	assert path_len == 101


#def test_sort_to_path():
#def test_list_biased_trjs():
#def test_cut_water_from_trjs():


