import numpy as np
from infretis.classes.orderparameter import OrderParameter
import MDAnalysis as mda
from structural import StructureAnalyser
from clustering import ClusterAnalyser

u = mda.Universe('lammps_input/lammps.data', format='DATA')

Ca = u.select_atoms('type 1 ')
ca_id_list = Ca.indices 

C = u.select_atoms('type 2')
c_id_list = C.indices 

Ow = u.select_atoms('type 4')
ow_id_list = Ow.indices

struct = StructureAnalyser()
cl = ClusterAnalyser()


class OrderX(OrderParameter):

    def __init__(self):
        super().__init__()

    def calculate(self, system):

        # set up system variables
        pos = system.pos.astype(np.float32)
        box = np.array([*system.box,90,90,90]).astype(np.float32)

        ca_pos = pos[ca_id_list]
        c_pos = pos[c_id_list]
        ow_pos = pos[ow_id_list]

        struct.update(box=box)

        c_ca_matr = struct.distance_matrix(c_pos, ca_pos)
        op, central_at_id = struct.x_min_distance(dist=c_ca_matr) # C-Ca 6th min OP

        # calculate CN

        cn_cc_ca = struct.CN(dist=c_ca_matr[central_at_id], d0=3.5, dmax=4.5) # C cental -- Ca CN
        central_at_pos = c_pos[central_at_id]
        cn_cc_c = struct.CN(pos_A=central_at_pos, pos_B=c_pos, d0=5.1, dmax=6.1) # C cental -- C CN
        cn_cc_ow = struct.CN(pos_A=central_at_pos, pos_B=ow_pos, d0=3.5, dmax=5.5)  # C cental -- Ow CN

        # cluster analysis

        cl.update(box, c_pos, ca_pos)
        n_cl,_ = cl.count()
        CI_cl_at_pos, _, CI_cl_n_at = cl.CI_cluster(central_at_id=central_at_id) # CI_cl_n_at -- cluster size

        # shape analysis

        Rg, K1, K2, _, _, _ = struct.Rg_K1_K2(pos=CI_cl_at_pos)
        
        return [-1*op, central_at_id,
                cn_cc_ca, cn_cc_c, cn_cc_ca+cn_cc_c, cn_cc_ow,
                CI_cl_n_at, n_cl, Rg, K1, K2]