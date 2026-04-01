import pickle, numpy as np, pandas as pd, os
from prody import *

g = open("ExtraInfo/realignDenseInfo.dmp",'rb') #info from chain alignment, has which uniprot ID
chainaligns = pickle.load(g)
g.close()
f = open("ExtraInfo/pyAlignsExpanded.dmp",'rb') #alignment data from readAlign.py (to get AL length)
aligns = pickle.load(f)
f.close()

pathToDimers = "KeyData/Dimers/" 


def getKeyRes(resnum,chain,direction):
    #returns coordinate of a key residue (dFg or aPe)
    #depending on the argument "direction", will look forward or backward if the residue is not present in the structure
    #-1 = backward, 1=forward, 0=fail if not present
    #second returned element is the difference between the requested and returned residue number
    offset=0
    returnAtom = chain.select(f"resnum {resnum} ca")
    if not (returnAtom):
        if direction:
            try:
                returnAtom, offset = getKeyRes(resnum+direction,chain,direction)
                offset+=direction
            except prody.atomic.select.SelectionError:
                return None, np.nan #this means we've hit the end of the protein
        else:
            return None , np.nan
    return returnAtom, offset

def potential(dimerFile):
    #determine if this file contains potentially-poised dimers
    #returns two bools for if A can reach into B and if B can reach into A
    cleanedName = dimerFile.replace(pathToDimers,'')
    splitName = cleanedName.split('-')
    PDBID = splitName[0] #PDBID, the first part of the dimer filename
    chainA = splitName[1] #the original chain that is now chain A in this file
    chainB = splitName[2].split('_')[0] #the original chain that is now chain B in this file
    try:
        uniA = chainaligns[f"{PDBID}_{chainA}".upper()]['bestuid']
        uniB = chainaligns[f"{PDBID}_{chainB}".upper()]['bestuid'] #the uniprot ID that this PDB's renumbering is based on
    except KeyError:
        print(f"{cleanedName}: Could not match Uniprot ID for PDBID {PDBID}",file=log)
        return (-1,-1)


    atoms = parsePDB(dimerFile) #load with Prody
    cA, cB = atoms.chain_A, atoms.chain_B
    if (not cA) or (not cB):
        print(f"{cleanedName}: Missing atoms in one chain.",file=log)
        return (-1,-1)
    
    #aside to identify phosphates in the activation loop, while we're here iterating through the structures
    ALofA = cA.select("resnum 1339to1915")
    ALofB = cB.select("resnum 1339to1915")
    try:
        names = np.concatenate([ALofA.getResnames(),ALofB.getResnames()]) #every residue name in each chain's AL
        if "TPO" in names or "SEP" in names or "PTR" in names: #i.e. a phosphorylation in the AL
            print(f"{cleanedName} is phosphorylated on the activation loop",file=log)
    except AttributeError:
        print(f"WARNING: Could not identify any activation loop residues for file {cleanedName}!",file=log)
    fA,fAoffset = getKeyRes(1339,cA,-1)
    fB,fBoffset = getKeyRes(1339,cB,-1) #dFg F of A and B
    pA,pAoffset = getKeyRes(1915,cA,1)
    pB,pBoffset = getKeyRes(1915,cB,1) #aPe P of A and B
    dA,_ =  getKeyRes(1013,cA,0) 
    dB,_ = getKeyRes(1013,cB,0) #hrD D of A and B

    missing=[] #atoms missing still
    toomany = [] #atoms with more than one hit
    for atom,name in zip([fA,fB,pA,pB,dA,dB],["fA","fB","pA","pB","dA","dB"]):
        if not atom:
            missing.append(name)
        elif len(atom)>1:
            toomany.append([name,len(atom)])

    if missing:
        print(f"{cleanedName}: Could not isolate key residues {missing}.",file=log)
        return (-1,-1)
    if toomany:
        for err in toomany:
            print(f"{cleanedName}: Multiple atoms ({err[1]}) detected for {err[0]}.",file=log)
        return (-1,-1)


    if (uniA in aligns.keys()) and (uniB in aligns.keys()):
        sequenceA = aligns[uniA]["sequence"]
        sequenceB = aligns[uniB]["sequence"]
        ALlenA = len(sequenceA[1339+fAoffset:1914+pAoffset].replace('-','')) #number of residues in AL from "G" of DFG to "A" of APE (inclusive)
        angstromsA = ALlenA*3.4 #(length in angstroms)
        ALlenB = len(sequenceB[1339+fBoffset:1914+pBoffset].replace('-','')) #number of residues in AL from "G" of DFG to "A" of APE (inclusive)
        angstromsB = ALlenB*3.4 #(length in angstroms)
    else:
        print(f"{cleanedName}: Could not find Uniprot ID {uniA} or {uniB} (PDBID {PDBID}) in alignment.",file=log)
        return (-1,-1)
    

    d1 = calcDistance(fA,dB)+calcDistance(dB,pA)
    d2 = calcDistance(fB,dA)+calcDistance(dA,pB)

    
    print(f"{cleanedName}, {d1[0]},{angstromsA},{d2[0]},{angstromsB},{fAoffset},{pAoffset},{fBoffset},{pBoffset},{int(d1[0]<=angstromsA)},{int(d2[0]<=angstromsB)},{uniA},{uniB}",file=dists) #writes calculated dists and cutoff


#runtime
log = open("ExtraInfo/LogFiles/Potential.log",'w') #will write log-like info (errors) to this file
dists = open("ExtraInfo/PotentialDists.csv",'w') #will write calculated distances here

#headers
dists.write("Name,Distance (A into B),ALLen (A into B),Distance (B into A),ALLen (B into A),F offset [A],P offset [A],F offset [B],P offset [B],Potential for A into B,Potential for B into A,ChainAUniprot,ChainBUniprot\n")

for i, filename in enumerate(os.listdir(pathToDimers)):
    poisable = potential(pathToDimers+filename)


log.close()
dists.close()
