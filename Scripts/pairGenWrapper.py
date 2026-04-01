import os, glob, time, subprocess,sys

start = time.time()

path = "./" #directory to work in
os.chdir(path) #ensures fetched PDBs end up in correct place

#>definitions

def readcsv(csvname):
    with open(csvname) as pdbs:
        pdblist = [line.split(',')[0] for line in pdbs.readlines()]
    return pdblist

#>parameters
filename = "ExtraInfo/pdbsForPairs.csv"

pdbids = readcsv(path+filename)

skipIfExists = False #if True, check if each pdb already has been processed by pairGen.py and skip if so

#extract which pdbid to initiate
assert(len(sys.argv)==2) #we should have the script name and a single number
pdbid = pdbids[int(sys.argv[1])]


#>execution
#file management
try:
    os.mkdir(path+"ExtraInfo/LogFiles/pairGenLogs")
except FileExistsError:
    pass


os.system(f'pymol -qdc "fetch {pdbid}"')
os.system(f'pymol -qrc {path}Scripts/pairGenRF.py {str(pdbid)}.cif > {path}ExtraInfo/LogFiles/pairGenLogs/{pdbid}.log')
os.system(f"rm {pdbid}.cif")