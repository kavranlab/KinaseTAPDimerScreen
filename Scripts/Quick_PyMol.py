from pymol import cmd
import sys

arguments = sys.argv[3:]
PDBID = str(arguments[0])
cmd.fetch(str(PDBID))
crystal_dim = cmd.get_symmetry(str(PDBID))
space_groups = open('space_groups.csv', 'w')
space_groups.write(str(crystal_dim)+'\n')
space_groups.close()
cmd.quit()