import pytest
import numpy as np
from ionicluster import ClusterAnalyser

@pytest.fixture
def box():
	return np.array([50, 50, 50, 90, 90, 90], dtype=float)

@pytest.fixture
def pos_A():
	return np.array([[0, 1, 1], 
					 [0, 2, 1],
					 [0, 1, 3], 
					 [1, 2, 1],
					 [1, 0, 0], 
					 [-1, 0, 1],
					 [19, 20, 21], 
					 [20, 20, 20]], dtype=float)

@pytest.fixture
def pos_B():
	return np.array([[1, 1, 1], 
					 [2, 2, 1],
					 [3, 1, 3], 
					 [1, 0, 2],
					 [2, 2, 2], 
					 [-1, -1, -1],
					 [19, 19, 19], 
					 [21, 21, 21]], dtype=float)

@pytest.fixture
def pos_A_B(pos_A, pos_B):
	return np.vstack([pos_A, pos_B])

def test_update(box, pos_A, pos_B, pos_A_B):

	cluster = ClusterAnalyser()

	cluster.update(box, pos_A)

	assert (cluster.pos == pos_A).all()

	cluster.update(box, pos_A, pos_B)

	assert (cluster.pos == pos_A_B).all()


def test_count(box, pos_A_B):

	cluster = ClusterAnalyser(box, pos_A_B)
	n_cl, cl_ids = cluster.count()

	assert n_cl == 2

	assert (cl_ids == [0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1]).all()


def test_CI_cluster(box, pos_A, pos_B):

	cluster = ClusterAnalyser(box, pos_A, pos_B)
	CI_cl_at_pos, CI_cl_at_ids, CI_cl_size = cluster.CI_cluster()

	assert (CI_cl_at_pos == [[ 0.,  1.,  1.],
 				  [ 0.,  2.,  1.],
 				  [ 0.,  1.,  3.],
 				  [ 1.,  2.,  1.],
 				  [ 1.,  0.,  0.],
 				  [-1.,  0.,  1.],
 				  [ 1.,  1.,  1.],
 				  [ 2.,  2.,  1.],
 				  [ 3.,  1.,  3.],
 				  [ 1.,  0.,  2.],
 				  [ 2.,  2.,  2.],
 				  [-1., -1., -1.]]).all()


	assert (CI_cl_at_ids == [ 0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13]).all()

	assert CI_cl_size == 12



def test_largest_cluster(box, pos_A, pos_B):

	cluster = ClusterAnalyser(box, pos_A, pos_B)
	LC_at_pos, LC_at_ids, LC_size = cluster.largest_cluster()

	assert (LC_at_pos == [[ 0.,  1.,  1.],
 				  [ 0.,  2.,  1.],
 				  [ 0.,  1.,  3.],
 				  [ 1.,  2.,  1.],
 				  [ 1.,  0.,  0.],
 				  [-1.,  0.,  1.],
 				  [ 1.,  1.,  1.],
 				  [ 2.,  2.,  1.],
 				  [ 3.,  1.,  3.],
 				  [ 1.,  0.,  2.],
 				  [ 2.,  2.,  2.],
 				  [-1., -1., -1.]]).all()


	assert (LC_at_ids == [ 0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13]).all()

	assert LC_size == 12


def test_cluster_by_id(box, pos_A, pos_B):

	cluster = ClusterAnalyser(box, pos_A, pos_B)
	cl_at_pos, cl_at_ids, cl_size = cluster.cluster_by_id(0)

	assert (cl_at_pos == [[ 0.,  1.,  1.],
 				  [ 0.,  2.,  1.],
 				  [ 0.,  1.,  3.],
 				  [ 1.,  2.,  1.],
 				  [ 1.,  0.,  0.],
 				  [-1.,  0.,  1.],
 				  [ 1.,  1.,  1.],
 				  [ 2.,  2.,  1.],
 				  [ 3.,  1.,  3.],
 				  [ 1.,  0.,  2.],
 				  [ 2.,  2.,  2.],
 				  [-1., -1., -1.]]).all()


	assert (cl_at_ids == [ 0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13]).all()

	assert cl_size == 12

def test_find_ox_ids():

	cluster = ClusterAnalyser()
	ox_ids = cluster.find_ox_ids([0, 2])

	print(ox_ids)

	assert (ox_ids == [0, 1, 2, 6, 7, 8]).all()