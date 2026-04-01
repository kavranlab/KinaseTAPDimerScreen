#imports
import numpy as np, time, pandas as pd
from prody import *
import sys, os, shutil

#parameters
rad = 3.5 + 1.6 #atomic radius plus radius of polypeptide chain to be fitting through (Ang)
res = 1 #Angstroms
Apoised,Bpoised=True,True #poised until proven otherwise
#Apoised means A is poised to be substrate

#paths
pathToDimers = 'KeyData/Dimers/' #the folder where all the dimers (pairs) may be found
potentialFile = 'ExtraInfo/PotentialDists.csv' #the file from the potentially poised script detailing the expectations for the activation loop
poisedDir = "ExtraInfo/poisedDimerPaths/"
unpoisedDir = "ExtraInfo/unpoisedDimers/"
relaxedLogs = "ExtraInfo/LogFiles/relaxLogs/"


#make necessary directories if not already present
try:
    os.mkdir(poisedDir)
except FileExistsError:
    pass
try:
    os.mkdir(unpoisedDir)
except FileExistsError:
    pass
try:
    os.mkdir(relaxedLogs)
except FileExistsError:
    pass

#input from outside
filenum = sys.argv[1]

#import data relevant to the run
info = pd.read_csv(potentialFile)
relevant = info.iloc[int(filenum)] #will use the nth row, where n is what is fed into command line

#extract from data table
filename = relevant["Name"]

print(f"Read file {filename}.")


#extract from data table
AtoB = float(relevant["Distance (A into B)"]) #Straightline distance for A's activation loop to each B's aspartate
BtoA = float(relevant["Distance (B into A)"])

AALlen = float(relevant["ALLen (A into B)"]) #Activation loop length for chain A
BALlen = float(relevant["ALLen (B into A)"]) #Activation loop length for chain B

AFoffset = int(relevant["F offset [A]"]) #number of residues from dFg to where we've deemed the AL starts
#(this only comes into play if dFg is unstructured, so we consider the last structured residue before to be the AL's start)

APoffset = int(relevant["P offset [A]"]) #same, but for the first residue after aPe if aPe is unstructured
BFoffset = int(relevant["F offset [B]"])
BPoffset = int(relevant["P offset [B]"])

#check if not potentially poised:
if AALlen<AtoB: Apoised=False; print(f"A not poised ({AALlen}<{AtoB})") #fail one direction
if BALlen<BtoA: Bpoised=False; print(f"B not poised ({BALlen}<{BtoA})")#fail other direction

if not (Apoised or Bpoised):
    shutil.copy2(pathToDimers+filename,unpoisedDir) #copies file to the unpoised directory
    print(f"Determined not potentially poised; moved {filename} to {unpoisedDir}")
    print("Ending calculation.")
    sys.exit()

startT=time.time() #time at beginning of calculations

#>>extract atom coordinates and generate occupied space map
try: atoms = parsePDB(pathToDimers+filename).select('noh') #remove hydrogens
except OSError: print(f"Filename {filename} not parseable. Exiting."); sys.exit()

A, B = atoms.select("chain A"), atoms.select("chain B") #each chain's atoms
occupiedA = A.select(f"(resnum <{1339+AFoffset} or resnum >{1915+APoffset}) and resnum != 1013").getCoords() #coordinates for each atoms
occupiedB = B.select(f"(resnum <{1339+BFoffset} or resnum >{1915+BPoffset}) and resnum != 1013").getCoords()
#(removes the activation loop, either from dFg to aPe (incluing F and P) or including the last structured residues on either end)
occupied=np.concatenate((occupiedA,occupiedB))

try:
    #target coordinates (catalytic aspartate)
    hrDA = A.select("resnum 1013 ca").getCoords()[0]
    hrDB = B.select("resnum 1013 ca").getCoords()[0]

    #endpoint coordinates (DFG-F and APE-P)
    dFgA = A.select(f"resnum {1339+AFoffset} ca").getCoords()[0]
    aPeA = A.select(f"resnum {1915+APoffset} ca").getCoords()[0]
    dFgB = B.select(f"resnum {1339+BFoffset} ca").getCoords()[0]
    aPeB = B.select(f"resnum {1915+BPoffset} ca").getCoords()[0]
except AttributeError:
    print(f"ERROR: ({filename}): Requisite atoms not present") #this error should have been caught by potentially poised
    sys.exit()


#range of space to consider
upperBound = np.max(occupied,axis=0) #vector of highest x,y,z coordinate in structure
lowerBound = np.min(occupied,axis=0) #same but lowest
span = upperBound-lowerBound #also a vector, the span in x y and z

upperEdge,lowerEdge = upperBound+(span/2),lowerBound-(span/2) #box to use as space (ends up twice as big as structure in each dimension)

xcoord,ycoord,zcoord = np.meshgrid(*[np.arange(low,high,res) for low,high in zip(lowerEdge,upperEdge)],indexing='ij')

#START space calculation
#noting coordinates occupied by atoms 
space=np.ones_like(xcoord,dtype="bool") #will hold unoccupied space

for coord in occupied: #note that any voxel within radius of an atom center is not in free space
    space[np.sqrt((xcoord-coord[0])**2+(ycoord-coord[1])**2+(zcoord-coord[2])**2)<=rad]=False

space[0,:,:]=False; space[-1,:,:]=False;space[:,0,:]=False; space[:,-1,:]=False;space[:,:,0]=False;space[:,:,-1]=False
#^make the bounding box "occupied space" for the initial path search, so the path doesn't use periodic boundary

spaceT = time.time()
print(f"Time to calculate space: {spaceT-startT:.0f}s") #this is usually a major component of total time
#END space calculation



#PARAMS & SETUP for path finding

#basic distances I don't want to keep calculating
rtwo = np.sqrt(2) #constant square root of 2
rthree = np.sqrt(3) #constant root 3

#parameters for path relaxation
n_iter = 500 #max of iterations to perform
converge_thres = 0 #when chain stops shortening by this amount, cut off simulation

rollparams = [(1,0),(-1,0),(1,1),(-1,1),(1,2),(-1,2),
              ((1,1),(0,1)),((-1,-1),(0,1)),((1,-1),(0,1)),((-1,1),(0,1)),
              ((1,1),(1,2)),((-1,-1),(1,2)),((1,-1),(1,2)),((-1,1),(1,2)),
              ((1,1),(0,2)),((-1,-1),(0,2)),((1,-1),(0,2)),((-1,1),(0,2)),
              ((1,1,1),(0,1,2)), ((-1,-1,-1),(0,1,2)),  ((-1,1,1),(0,1,2)),  ((1,-1,-1),(0,1,2)),
               ((1,-1,1),(0,1,2)), ((-1,1,-1),(0,1,2)), ((1,1,-1),(0,1,2)),  ((-1,-1,1),(0,1,2))
              ]
#parameters for numpy.roll, moving cardinal directions, then diagonally between, then corner-diagonally
#first element is the magnitude to roll (i.e. 1=forward, -1=backward), second is the dimension(s) along which to do so...
#so ((1,1),(1,2)) means to roll forward along both dimensions 1 and 2
#first 6 are cardinal directions (squares with dist 1 from home square),
#next 12 are diagonals between this (squares with dist sqrt(2) from home square),
#final 8 are diagonals that share only vertex with home square (dist sqrt(3))

#functions needed
def getLen(chain):    #length of chain for any snapshot
    chainlen = np.sum(np.sqrt(np.sum((chain[1:]-chain[:-1])**2,axis=1)))
    return chainlen

def walkback(Dist,origin):  #provides series of coordinate indices for the path back to the start (0-distance) voxel
    walkinds = [] #will hold indices of walk
    loc=origin
    while True:
        moddist = Dist.copy()
        moddist[loc[0]-1:loc[0]+2,loc[1]-1:loc[1]+2,loc[2]-1:loc[2]+2] -= 10000. #only voxels within 1 step can be minima
        loc = np.random.choice(np.flatnonzero(moddist == moddist.min())) #this randomly chooses between "equally good" steps
        loc = np.unravel_index(loc,Dist.shape)
        walkinds.append(loc)
        if not Dist[loc]:
            break
    return walkinds

def dvdt(r, v): #elastic in viscous medium model
    #parameters of model
    k = 0.1
    c = 0.4

    elast = k*(r[2:]-r[1:-1])-k*(r[1:-1]-r[:-2])
    visc = -1*c*v
    returnv = np.zeros_like(v) + visc
    returnv[1:-1] += elast
    return returnv

def solvepath(dCoord, pCoord, fCoord,tunnelthres=rad*2.2):
    #tunnelthres is how many angstroms from the HRD-D,aPe-P,dFg-F we count 
    pathstart = time.time()

    dist = np.full_like(space,np.inf,dtype="float64") #starting infinite distance, then keeping any lower distances found
    dist[(np.sqrt((xcoord-dCoord[0])**2+(ycoord-dCoord[1])**2+(zcoord-dCoord[2])**2))\
                  +(~space*100000000.) < tunnelthres] = 0.0 #"tunneling" outwards, starting anywhere within range


    while True: #while any non-occupied space doesn't have a distance calculated
        distRound = dist.copy() #the distances calculated before this round of calculation
        for i, param in enumerate(rollparams):
        #for each direction to calculate distance
            shifted = np.roll(distRound,*param) #distance matrix shifted in a direction
            if i <= 5: #if horizontal/vertical not diagonal
                newdist=(shifted+1.0)
            elif i <= 17: #if a cube with a shared edge
                newdist=(shifted+rtwo)
            else: #if a cube with a shared vertex
                newdist=(shifted+rthree)
            rewrite = (newdist<dist) & space #where to overwrite with a newly-found distance
            dist[rewrite]=newdist[rewrite]
        if np.all(dist == distRound):
            break #indicates iteration can't calc any more distances
    
    Pdist = np.sqrt((xcoord-pCoord[0])**2+(ycoord-pCoord[1])**2+(zcoord-pCoord[2])**2)
    Fdist = np.sqrt((xcoord-fCoord[0])**2+(ycoord-fCoord[1])**2+(zcoord-fCoord[2])**2)
    #distances of voxels to P and F alpha carbons

    nearP = np.nan_to_num((Pdist>tunnelthres)*np.inf, posinf=np.inf) #is 0 if within initial distance of P, infinity otherwise
    nearF = np.nan_to_num((Fdist>tunnelthres)*np.inf, posinf=np.inf) #is 0 if within initial distance of F, infinity otherwise
    anchorP = np.unravel_index(np.argmin(Pdist+dist+nearP),space.shape)
    #voxel with the minimum total distance, from P-calpha to a calculated voxel and from that calculated voxel to D...
    #but only within the initial step radius
    anchorF = np.unravel_index(np.argmin(Fdist+dist+nearF),space.shape)

    if anchorP==(0,0,0) or anchorF==(0,0,0):
        #indicates everywhere was infinity; i.e. no overlap between iteratively-found distances and voxels within range of P/F
        if tunnelthres+1 <= rad*2.5: #we've not gone too far
            print(f"Failed with a tunnel threshold {tunnelthres}. Trying larger search radius.")
            return solvepath(dCoord,pCoord,fCoord,tunnelthres=tunnelthres+1)
        else:
            print(f"ERROR ({filename}): Could not find a path to surface of protein from key residues.")
            sys.exit() #note there are only 2 ways for sys.exit to get called, and the both throw explicit error messages like this.

    pathT=time.time()

    print(f"Time to find path: {pathT-pathstart:.0f}s")
    print(f"Approximate distance to APE: {dist[anchorP]}")
    print(f"Approximate distance to DFG: {dist[anchorF]}")

    oneway = walkback(dist,anchorP) #gets coordinates of the path from D to P
    oneway.reverse()
    returning =  walkback(dist,anchorF) #gets coordinates of the path from D to F
    Dindex = len(returning)+1 #index of the path where the HRD anchor is

    pathX = [fCoord[0]]+[xcoord[ind] for ind in returning]+[dCoord[0]]+[xcoord[ind] for ind in oneway]+[pCoord[0]]
    pathY = [fCoord[1]]+[ycoord[ind] for ind in returning]+[dCoord[1]]+[ycoord[ind] for ind in oneway]+[pCoord[1]]
    pathZ = [fCoord[2]]+[zcoord[ind] for ind in returning]+[dCoord[2]]+[zcoord[ind] for ind in oneway]+[pCoord[2]]
    #this is the approximate path found on a grid
    #using the path found plus the true coordinates of the calpha atoms of the key residues



    #model path as elastic string to collapse to correct length
    r = np.array([pathX,pathY,pathZ]).T #initial position of chain
    v = np.zeros_like(r) #initial velocity of chain elements

    rvals = []

    startsim = time.time()
    for i in range(n_iter): #simulation
    #dt is implicitly 1
        change = dvdt(r,v)
        v += change

        #clean up velocity to prevent clashes
        for i, pos in enumerate(r):
        #i is the chain index and r is its position in space
            dists = np.sqrt(np.sum((pos-occupied)**2,axis=1)) #list of distances to each atom

            atomToVertex = [(pos-occupied[problem]).flatten() for problem in np.argwhere(dists<=rad)]
            vComp = np.array([np.dot(aTV,v[i]) for aTV in atomToVertex])
            movingIn = np.where(vComp<0)[0] #which indices in vComp and atomToVertex represent movement TOWARDS an atom center
            if len(movingIn)==1: #if moving towards one atom
                v[i] -= atomToVertex[movingIn[0]]*vComp[movingIn[0]] / np.dot(atomToVertex[movingIn[0]],atomToVertex[movingIn[0]])
                #remove the component of velocity towards the atom
            elif len(movingIn)==2:
                v1,v2 = atomToVertex[movingIn[0]],atomToVertex[movingIn[1]] #the vectors from the problematic atoms to the chain vertex
                projectTo=np.cross(v1,v2) #want to only keep velocity perpendicular to each direction pointing to the atom centers
                v[i] = projectTo*np.dot(v[i],projectTo)/np.dot(projectTo,projectTo) #projection of the velocity onto this orthogonal vector
            elif len(movingIn)>=3:
                #i.e. in range of three or more atoms
                v[i]=np.array([0,0,0]) #freeze this atom as it's being dragged in a direction into three atoms
                
        v[Dindex] = np.array([0,0,0]) #no velocity allowed for the HRD anchor


        r += v
        rvals.append(r.copy())
        
        #test for convergence
        if len(rvals) > 30: #if run long enough to do boxcar average
            if np.mean([getLen(chain) for chain in rvals[-21:-11]])-np.mean([getLen(chain) for chain in rvals[-11:-1]]) <= converge_thres:
                break


    print(f"Time to relax: {time.time()-startsim:.1f}s")
    return rvals #the solution

foundPaths = [] #the found paths to be written into the output PDB file

if Apoised:
    print("Solving path for A reaching into B.")
    rvalsA = solvepath(hrDB,aPeA,dFgA)
    np.save(relaxedLogs+filename.replace(".pdb","")+"-Aloop.npy",rvalsA) #saving the evolution of the path

    Asol = rvalsA[-1] #relaxed path
    Alen = getLen(Asol) #length of relaxed path
    foundPaths.append((Asol,"X")) #will label this path X
    if Alen > AALlen: #if found shortest path is longer than activation loop
        print(f"A is unpoised ({Alen:.1f}>{AALlen:.1f}).")
        Apoised=False
    else:
        print(f"A is poised ({Alen:.1f}<{AALlen:.1f})")

if Bpoised:
    print("Solving path for B reaching into A.")
    rvalsB = solvepath(hrDA,aPeB,dFgB)
    np.save(relaxedLogs+filename.replace(".pdb","")+"-Bloop.npy",rvalsB) #saving the evolution of the path

    Bsol = rvalsB[-1] #relaxed path
    Blen = getLen(Bsol) #length of relaxed path
    foundPaths.append((Bsol,"Y")) #will label this path Y
    if Blen > BALlen: #if found shortest path is longer than activation loop
        print(f"B is unpoised ({Blen:.1f}>{BALlen:.1f}).")
        Bpoised=False
    else:
        print(f"B is poised ({Blen:.1f}<{BALlen:.1f})")



pared = A.select(f"(resnum <{1339+AFoffset} or resnum >{1915+APoffset}) and resnum != 1013").copy()+B.select(f"(resnum <{1339+BFoffset} or resnum >{1915+BPoffset}) and resnum != 1013").copy() #pared down atoms

print("Preparing PDB file with paths")
for solution,chname in foundPaths: #add each path to this new PDB file
    writeout = AtomGroup(filename.replace(".pdb","")+"-Path"+chname)
    length = solution.shape[0] #number of vertices in the path chain
    writeout.setCoords(solution) #make "atoms" at each path vertex

    writeout.setNames(np.full(length,"I")) #make them all "iodine"

    writeout.setResnames(np.full(length,"Pth")) #resdues are all path

    writeout.setResnums(np.arange(1,length+1)) #number the residues
    writeout.setChids(np.full(length,chname)) #chain is as assigned above
    pared = pared + writeout #add this path to the current set of atoms

newname = f"{'A' if Apoised else 'O'}{'B' if Bpoised else 'O'}"+filename

print(f"Determined that A is{' not' if not Apoised else ''} poised for phosphorylation.")
print(f"Determined that B is{' not' if not Bpoised else ''} poised for phosphorylation.")

if Apoised or Bpoised:
    writePDB(poisedDir+newname,pared)
    print(f"Wrote {newname} to {poisedDir}")
else:
    writePDB(unpoisedDir+newname,pared)
    print(f"Wrote {newname} to {unpoisedDir}")

print(f"Total time to run: {time.time()-startT:.0f}s")