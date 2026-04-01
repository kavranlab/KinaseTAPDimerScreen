from prody import *
import numpy as np, pandas as pd, os, pickle, time

#>parameters
KLIFSfile = "KeyData/InputFiles/KLIFS_export071723.csv"
alignsFile = "ExtraInfo/pyAlignsExpanded.dmp"

logFile = "ExtraInfo/LogFiles/filterPDBs.log"

#>script
KLIFSdata = pd.read_csv(KLIFSfile)

f = open(alignsFile,'rb') #alignment data from readAlign.py
aligns = pickle.load(f)
f.close()
allowedUni = aligns.keys() #known Uniprot IDs for human protein kinases in the alignment

log = open(logFile,'w')

res =  [] #resolutions
space= [] #space groups
dims = [] #dimensions of unit cell
PTMs = [] #list of integer residue locations of PTMs
uIDs = [] #uniprot IDs
keep = [] #whether or not to keep this entry
#will store dummy (empty) information in the dataframe to begin with,
#this version is saved so we can reference later before removing all we don't want to keep

KLIFSsubset = KLIFSdata.drop_duplicates(subset="PDB",ignore_index=True) #only iterate over each PDBID once

start = time.time()
for i, pdbid in enumerate(KLIFSsubset["PDB"]):
    if i%10==0:
        print(f"Processing kinase #{i} (t: {(time.time()-start):.2f}s)",file=log)
    #get PDB info
    try:
        if pdbid:
            h = parsePDBHeader(pdbid)
        else:
            raise OSError
    except OSError: #catches no pdbid and invalid pdbid
        #add None or equvalent to lists
        res.append(np.NaN)
        space.append('')
        dims.append([0,0,0,0,0,0])
        PTMs.append([])
        uIDs.append([])
        keep.append(False)
        os.system(f"rm {pdbid}.pdb.gz")
        os.system(f"rm {pdbid}.cif")
        continue

    #get space group & filter out non-crystal structures
    if 'X-RAY' in h['experiment']:

        #get resolution
        res.append(h['resolution'])
        
        space.append(h['space_group'])
        os.system('pymol -qrc Scripts/Quick_PyMol.py '+str(pdbid)) #get unit cell dimensions
        with open('space_groups.csv') as space_group:
            crystal_dim = space_group.readline()
            unitcell = crystal_dim[1:-1].split(',')[:-1] #dimensions and angles of unit cell
            dims.append([float(dim) for dim in unitcell])
    else:
        res.append(np.NaN)
        space.append('')
        dims.append([0,0,0,0,0,0])
        PTMs.append([])
        uIDs.append([])
        keep.append(False)
        os.system(f"rm {pdbid}.pdb.gz")
        os.system(f"rm {pdbid}.cif")
        continue

    #get uniprot ID
    uniprotID = [] #not found yet
    polymers=h['polymers']
    kinasepoly = [] #which polymer(s) is the kinase(s)
    for polymer in polymers:
        for db in polymer.dbrefs: #for each database accession known
                if db.accession in allowedUni:
                    uniprotID.append(db.accession)
                    kinasepoly.append(polymer)
    uIDs.append(uniprotID)
    if not uniprotID:
        print(f"Could not obtain uniprot ID for PDB ID {pdbid}.",file=log)
        PTMs.append([])
        keep.append(False)
        os.system(f"rm {pdbid}.pdb.gz")
        os.system(f"rm {pdbid}.cif")
        continue

    #get location of phosphorylations
    PTMlist = [] #locations of phosphorylations
    for pol in kinasepoly:
        if pol.modified:
            for mod in pol.modified: #for each modification
                if ('TPO' in mod or 'SEP' in mod or 'PTR' in mod):
                    PTMlist.append(int(mod[2])) #residue location of modification 
    PTMs.append(PTMlist)
    keep.append(True)
    os.system(f"rm {pdbid}.pdb.gz")
    os.system(f"rm {pdbid}.cif")
    

saved = pd.DataFrame({
    "Name":KLIFSsubset["NAME"],
    "PDB":KLIFSsubset["PDB"],
    "Resolution":res,
    "Space Group":space,
    "Dimensions":dims,
    "Phosphosites":PTMs,
    "Uniprot ID":uIDs
})

saved.to_pickle("ExtraInfo/UnfilteredStructures.pkl")
good = saved[keep].reset_index(drop=True)
good.to_pickle("ExtraInfo/FilteredStructures.pkl")

#side function: modify KLIFS table to have just PDBIDs, chain names, and activation hallmarks (DFG/aC)
subtable  = KLIFSdata[["PDB","CHAIN","DFG","AC_HELIX"]]
subtable.to_csv("KeyData/KLIFSActivationHallmarks.csv")

log.close()