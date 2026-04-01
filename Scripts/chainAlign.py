import pickle, numpy as np, pandas as pd,time
from prody import *

pathForPDBs = 'ExtraInfo/tempProdyStructs/'

pathPDBFolder(folder=pathForPDBs)

#load alignment
with open("ExtraInfo/pyAlignsExpanded.dmp",'rb') as f:
    aligns = pickle.load(f)

#initialize log file
log = open("ExtraInfo/LogFiles/chainAlign.log",'w')

#load representative structures
reps = pd.read_pickle("ExtraInfo/ClusteredStructures.pkl")
reps = reps.xs(0,level=1) #subtable of only the representative structures

chainaligns = {} #realignment information

start = time.time()

for pdbid in reps["PDB"]:
    atoms, head = parsePDB(pdbid,header=True)
    chains = {}

    #get polymers in this file
    for poly in head['polymers']:
        seq = poly.sequence
        chain = poly.chid
        if chain in chains.keys():
            print(f"Got more than one chain with ID {chain} in PDB {pdbid}",file=log)
        uni = [dbref.accession for dbref in poly.dbrefs if dbref.accession in aligns.keys()] #uniprot ID associated
        if len(np.unique(uni))>1:
            print(f"Obtained uniprot IDs {uni} for pdbid {pdbid}",file=log)
        chains[chain]={'ChainSeq':seq,'UniID':uni}
    
    for chain, info in chains.items():
        #extract sequence from atoms in structure
        try:
            aNums,aLetters = atoms.select("protein and chain "+chain).getResnums(),atoms.select("protein and chain "+chain).getSequence().upper()
        except AttributeError:
            continue #means this chain does not have protein in it
        aLetters = np.array([letter for letter in aLetters]) #convert to character array
        uniqueNums,inds = np.unique(aNums,return_index=True) #unique residue numbers
        uniqueLetters = aLetters[inds] #one letter per residue


        newseq = ''
        for resnum in range(uniqueNums.min(),uniqueNums.max()+1):
            if resnum in uniqueNums:
                newseq+=uniqueLetters[uniqueNums==resnum][0] #residue at this position
            else:
                newseq+='-' #add empty character for where structure not present
        
        newseqAr = np.array([charac for charac in newseq])

        uniID = info["UniID"] #should be the only one
        if not uniID:
            #this chain is not a kinase
            continue
        expUniID = uniID+[uid + '-2' for uid in uniID if uid+'-2' in aligns.keys()] #additional kinase domain sequences, if uniprot ID has multiple kinase domains

        #identify best fit to the MSA
        bestfit = 0
        bestoffset = 0
        bestuid = ''
        realign = []
        for uid in expUniID: #all potential sequences that could match this chain's
            alignSeq = aligns[uid]["sequence"].upper() #sequence of alignment for this uniprot ID
            condensed = alignSeq.replace('-','') #just the amino acids of the kinase domain
            condensedAr = np.array([charac for charac in condensed]) #make it a character array
            alignAr = np.array([charac for charac in alignSeq])

            PDBregister = np.full(len(newseq)+len(condensed),'*') #block of characters to slide against each other to find correct offset
            Alignregister = np.full_like(PDBregister,'^')

            PDBregister[:len(newseqAr)]=newseqAr
            Alignregister[len(newseqAr):]=condensedAr

            offsets = np.arange(len(PDBregister)) #all possible offsets between the sequences
            fits = np.array([np.sum(np.roll(PDBregister,offset)==Alignregister) for offset in offsets]) #number of matches between the sequences for each offset
            if fits.max()>bestfit:
                bestfit = fits.max()
                bestoffset = offsets[np.argmax(fits)]-len(newseqAr) #offset between beginning of structure sequence and beginning of alignment sequence
                bestuid = uid

                uMin,uMax = uniqueNums.min(),uniqueNums.max()
                numgaps = np.cumsum(alignAr == '-') #number of dashes up to and including each position in the big MSA
                realign = [uMin-bestoffset-gapct+i if (alignAr[i]!='-' and i-bestoffset-gapct+uMin>=uMin and i-bestoffset-gapct+uMin<=uMax) else '-' for i,gapct in enumerate(numgaps)]
                #^generates realignment lookup table
        if bestfit>=200: #i.e. if we have >=200 properly-renumbered residues (otherwise this chain just gets passed over)
            chainaligns[pdbid.upper()+"_"+chain.upper()]={
                'bestfit':bestfit,
                'bestoffset':bestoffset,
                'bestuid':bestuid,
                'realign':realign,
                'newseq':newseq,
            }
    
with open("ExtraInfo/realignDenseInfo.dmp",'wb') as f:
    pickle.dump(chainaligns,f)
#save all of the info about the realignment here
            
output = pd.DataFrame()
for chainID, data in chainaligns.items():
    output[chainID]=data["realign"]

output["Total"]=np.arange(1,len(alignAr)+1) #universal numbers
with open("ExtraInfo/NewConversionTable.dmp",'wb') as dumpFile:
    pickle.dump(output.to_dict(orient="list"),dumpFile)
end = time.time()
print(f"Time: {end-start:.0f}s",file=log)

log.close()