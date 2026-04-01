import numpy as np, pandas as pd, glob, os, shutil

#scrape phosphorylation state from potentially-poised logfile
with open("ExtraInfo/LogFiles/Potential.log") as f:
    lines = f.readlines()
    phosphoDimers = [line.split(' ')[0] for line in lines if "phosphorylated" in line]
    #^ID's dimers with phospho-activation loops from potentiallypoised.py's log

bools = pd.read_csv("ExtraInfo/PotentialDists.csv",usecols=[0,1,2,3,4,11,12])
BSAs = pd.read_csv("ExtraInfo/PairBSAVals.txt",delimiter='\t',names=["Name","BSA"])
poisedDat = pd.read_pickle("ExtraInfo/PoisedDistances.pkl")
combined = BSAs.merge(bools, on="Name").merge(poisedDat,left_on="Name",right_index=True)

poisedFiles = [i.split('/')[-1][2:] for i in glob.glob("ExtraInfo/poisedDimerPaths/*.pdb")] #all poised files, per the poised script
combined["PDB"] = [name[:4] for name in combined["Name"]]
combined["Phosphorylated"]=[name in phosphoDimers for name in combined["Name"]]
combined["Poised"]=[name in poisedFiles for name in combined["Name"]]

#checking poisedness is appropriate
for i, row in combined.iterrows():
    if row["Poised"]:
        assert (row["Adist"]<=row["Amax"])|(row["Bdist"]<=row["Bmax"])


combined["BSA"]=[float(i) for i in combined["BSA"]] #convert to floats from strings

#adding KLIFS-computed activation hallmarks
hallmarks = pd.read_csv("KeyData/KLIFSActivationHallmarks.csv")
Adfg,Bdfg,Aac,Bac = [],[],[],[] #empty lists to hold the DFG and aC statuses for each chain
for name,pdb in zip(combined["Name"],combined["PDB"]):
    chainA = name.split('-')[1]
    chainB = name.split('-')[2].split('_')[0] #the original names of what are now chains A and B
    Arow = hallmarks[(hallmarks["PDB"]==pdb) & (hallmarks["CHAIN"]==chainA)]
    Brow = hallmarks[(hallmarks["PDB"]==pdb) & (hallmarks["CHAIN"]==chainB)]
    #add the pertinent information--if 0  entries are found, returns ERR instead; if more than 1, take the first (usually means two models which usually are same)
    try: Adfg.append(Arow.iloc[0]["DFG"])
    except IndexError: Adfg.append("ERR")
    try: Bdfg.append(Brow.iloc[0]["DFG"])
    except IndexError: Bdfg.append("ERR")
    try: Aac.append(Arow.iloc[0]["AC_HELIX"])
    except IndexError: Aac.append("ERR")
    try: Bac.append(Brow.iloc[0]["AC_HELIX"])
    except IndexError: Bac.append("ERR")

combined["A-DFG"]=Adfg; combined["B-DFG"]=Bdfg; combined["A-aC"]=Aac; combined["B-aC"]=Bac


combined.to_pickle("ExtraInfo/AllCombinedPoisedData.pkl")

#save subset of table with salient information
trueDimers = combined[(combined["BSA"]>500.0) & combined["Poised"]] #sub-data table
trueDimers = trueDimers[["Name","BSA","PDB","ChainAUniprot","ChainBUniprot","Phosphorylated"]]

#identify heterodimers
heterodimers = trueDimers[[a!=b for a,b in zip(trueDimers["ChainAUniprot"],trueDimers["ChainBUniprot"])]]
trueDimers = trueDimers[[a==b for a,b in zip(trueDimers["ChainAUniprot"],trueDimers["ChainBUniprot"])]]

#clean up and add group data
families=pd.read_csv("KeyData/InputFiles/kinhubNames.csv",encoding='latin-1')
trueDimers["UniprotID"]=[uID[:6] for uID in trueDimers["ChainAUniprot"]] #since all heterodimers have been removed
trueDimers.drop(columns=["ChainAUniprot","ChainBUniprot"],inplace=True)
trueDimers=trueDimers.merge(families[['Group','UniprotID']].drop_duplicates("UniprotID"),how='left',on="UniprotID")

trueDimers.to_csv("KeyData/TrueDimerData.csv")
heterodimers.to_csv("ExtraInfo/Heterodimers.csv")

#copy dimers to new folder if they're true dimers
try:
    os.mkdir("KeyData/FinalDimers")
except FileExistsError:
    pass

for i,row in trueDimers.iterrows():
    shutil.copy2("KeyData/Dimers/"+row["Name"],"KeyData/FinalDimers/"+row["Name"])