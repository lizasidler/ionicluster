import pytest
import numpy as np
from ionicluster import StructureAnalyser

@pytest.fixture
def box():
	return np.array([50, 50, 50, 90, 90, 90], dtype=float)

@pytest.fixture
def pos_A():
	return np.array([[0, 0, 1], 
					 [0, 0, 2],
					 [0, 0, 3], 
					 [0, 0, 4]], dtype=float)

@pytest.fixture
def pos_B():
	return np.array([[1, 0, 1], 
					 [1, 0, 2],
					 [1, 0, 3], 
					 [1, 0, 4]], dtype=float)

def test_update(box, pos_A, pos_B):

	structure = StructureAnalyser()

	structure.update(box, pos_A, pos_B)

	assert (structure.pos_A == pos_A).all()
	assert (structure.pos_B == pos_B).all()



def test_Rg_K1_K2(box, pos_A):

	structure = StructureAnalyser(box, pos_A)

	Rg, K1, K2, L0, L1, L2 = structure.Rg_K1_K2()

	assert Rg == 1.118033988749895 and K1 == 0 and K2 == 1 and L0 == 1.25 and L1 == 0 and L2 == 0



def test_CN(box, pos_A, pos_B):

	structure = StructureAnalyser(box, pos_A)

	CN = structure.CN(d0=1, dmax=2)

	np.testing.assert_allclose(CN, [1., 2., 2., 1.])

	structure = StructureAnalyser(box, pos_A, pos_B)

	CN = structure.CN(d0=1.5, dmax=2)

	np.testing.assert_allclose(CN, [2., 3., 3., 2.])


def test_rdf(box, pos_A, pos_B):

	structure = StructureAnalyser(box, pos_A)

	rdf, bin_centers = structure.rdf(bins=10, r_max=4)

	np.testing.assert_allclose(rdf, [0., 0., 0.294489, 0., 0.06115072, 0., 0., 0.01103608, 0., 0.], rtol=1e-6)
	np.testing.assert_allclose(bin_centers, [0.2, 0.6, 1., 1.4, 1.8, 2.2, 2.6, 3., 3.4, 3.8])

	structure = StructureAnalyser(box, pos_A, pos_B)

	rdf, bin_centers = structure.rdf(bins=10, r_max=4)

	np.testing.assert_allclose(rdf, [0., 0., 0.196326, 0.15122408, 0., 0.04099114, 0., 0.01103608, 0., 0.], rtol=1e-6)
	np.testing.assert_allclose(bin_centers, [0.2, 0.6, 1., 1.4, 1.8, 2.2, 2.6, 3., 3.4, 3.8])



def test_x_min_distance(box, pos_A, pos_B):

	pos_A = np.array([[0, 0, 1],
					  [-10, 0, 1]], dtype=float)

	pos_B = np.array([[0, 0, 2], 
					 [0, 0, 3],
					 [0, 0, 4], 
					 [0, 0, 5],
					 [0, 0, 6],
					 [0, 0, 7],
					 [0, 0, 8]], dtype=float)

	structure = StructureAnalyser(box, pos_A, pos_B)

	x_min_distance, x_min_distance_at_id = structure.x_min_distance(x = 6)

	print(x_min_distance, x_min_distance_at_id)

	assert x_min_distance == pytest.approx(6, rel=1e-6) and x_min_distance_at_id == 0