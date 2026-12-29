from ase.io import read, write
import os
import subprocess
import MDAnalysis as mda


u = mda.Universe('lammps.data')

u.add_TopologyAttr('name', u.atoms.types)


for i, name in enumerate(u.atoms.names):
	if name=='1':
		u.atoms[i].name = 'Ca'

	if name=='2':
		u.atoms[i].name = 'C'

	if name=='3':
		u.atoms[i].name = 'O'

	if name=='4':
		u.atoms[i].name = 'O'

	if name=='5':
		u.atoms[i].name = 'H'


#CaCO = u.select_atoms('name Ca or name C or name O')
CaCO = u.select_atoms('type 1 or type 2 or type 3')

#u.atoms.write('run_2.pdb')
CaCO.write('lammps.pdb')
u.atoms.write('lammps_all.pdb')
