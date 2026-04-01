import numpy as np, pandas as pd, time
from sklearn.cluster import AgglomerativeClustering

#>definitions
def diag(x,y,theta):
    #the length of the diagonal originating from vectors length x and y with angle theta between
    #theta in rads
    return np.sqrt(x**2+y**2-(2*x*y*np.cos(np.pi-theta)))

def lcv(A1,B1,C1,a1,b1,g1,A2,B2,C2,a2,b2,g2):
    #LCV between unit cells of dimensions a,b,c,alpha,beta,gamma
    dg1,dg2 = diag(A1,B1,g1), diag(A2,B2,g2) #gamma diagonal
    db1,db2 = diag(A1,C1,b1), diag(A2,C2,b2)
    da1,da2 = diag(B1,C1,a1), diag(B2,C2,a2)
    LCVg = np.abs(dg1-dg2)/np.minimum(dg1,dg2)
    LCVb = np.abs(db1-db2)/np.minimum(db1,db2)
    LCVa = np.abs(da1-da2)/np.minimum(da1,da2)
    return np.maximum(LCVg,np.maximum(LCVb,LCVa))

def getLCVMatrix(UClist,asDegrees=True):
    #get symmetric matrix of pairwise LCVs for a list of unit cell dimensions
    A,B,C,a,b,g = UClist[:,0],UClist[:,1],UClist[:,2],UClist[:,3],UClist[:,4],UClist[:,5]
    if asDegrees:
        a,b,g = a*(np.pi/180), b*(np.pi/180), g*(np.pi/180) #conversion to radians
    As,Bs,Cs,aS,bS,gS = np.meshgrid(A,A),np.meshgrid(B,B),np.meshgrid(C,C),\
                        np.meshgrid(a,a),np.meshgrid(b,b),np.meshgrid(g,g)
    #get pairwise combinations of A,B,C (side lengths of unit cell) and a,b,g (angles) in a matrix
    return (lcv(As[0],Bs[0],Cs[0],aS[0],bS[0],gS[0],As[1],Bs[1],Cs[1],aS[1],bS[1],gS[1]))

def getClusters(group):
    #returns clusterings as a list of IDs for a group of structures
    if len(group.index)==1:
        return np.zeros(1,dtype=int) #single-member group
    UCdims = np.array([np.array(dim) for dim in group["Dimensions"]])
    LCVmat = getLCVMatrix(UCdims)
    clustering = AgglomerativeClustering(affinity='precomputed',linkage='complete',
                                     distance_threshold=LCVmax,
                                     n_clusters=None).fit(LCVmat)
    return clustering.labels_



#>parameters
LCVmax = 0.02 #maximum LCV allowed within cluster
#if two structures are within this LCV (w/same space group, etc.), they're redundant

#>script
filtered = pd.read_pickle("ExtraInfo/FilteredStructures.pkl")

filtered["hasPAnywhere"]=[bool(Ps) for Ps in filtered["Phosphosites"]]
filtered["condUniID"] = [''.join(uList) for uList in filtered["Uniprot ID"]] #turns list of uniprot IDs to a string for sorting

grouper = filtered.groupby(["condUniID","Space Group","hasPAnywhere"]) #groups potentially redundant structures together

#list of dataframes where each dataframe is a potentially redundant group
groupings = [grouper.get_group(gname).reset_index(drop=True) for gname in grouper.groups.keys()]
uniqueClusters=[] #list of dataframes, each representing one "unique" structure
uniqueIDs = [] #names for unique clusters ([p or no p][kinase name]-[space group]-[representative PDB])
uniquePDBs = [] #PDBIDs for representative structures
uniqueNames = [] #names of rep structure kinases

start=time.time()
for i, g in enumerate(groupings):
    if i%10==0:
        print(f"\n\nClustering group {i} of {len(groupings)} (t: {time.time()-start:.2f}s)\n\n")
    #clusters of redundant structures within each group
    g["Cluster"]=getClusters(g)
    uniqueGrouper = g.groupby(["Cluster"])
    for gname in uniqueGrouper.groups.keys():
        cluster = uniqueGrouper.get_group(gname).sort_values("Resolution").reset_index(drop=True)
        uniqueClusters.append(cluster)
        rep = cluster.iloc[0] #the structure that is representative of the cluster
        PDBname = rep['PDB'] #PDBid that will be representative for cluster
        cName = f"{'p'*rep['hasPAnywhere']}{rep['Name'].split(' ')[0]}-{rep['Space Group'].replace(' ','_')}-{PDBname}"
        uniqueIDs.append(cName)
        uniquePDBs.append(rep['PDB'])
        uniqueNames.append(rep['Name'])

#save table summarizing clustering
summaryTable=pd.concat(uniqueClusters,keys=uniqueIDs,names=["Cluster ID,Cluster Entry"])
summaryTable.to_pickle("ExtraInfo/ClusteredStructures.pkl")
summaryTable.to_csv("KeyData/ClusteredStructures.csv")

#save list of PDB IDs to use going forward
pdblist = open("ExtraInfo/pdbsForPairs.csv","w")
pdblist.writelines([f"{pdbid},{name}\n" for pdbid,name in zip(uniquePDBs,uniqueNames)])
pdblist.close()