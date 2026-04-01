from pymol import cmd, stored
import os, sys, pickle


arguments = sys.argv[3:]
PDBfile = str(arguments[0])

cmd.set("max_threads",2)

path = "./" #directory to work in

#file management
name = PDBfile.split('.')[0] #PDBid
try:
    os.mkdir(path+"KeyData/Dimers")
except FileExistsError:
    pass
try:
    os.mkdir(path+"ExtraInfo/RejectedPairs")
except FileExistsError:
    pass
try:
    os.mkdir(path+"ExtraInfo/SASAFiles")
except FileExistsError:
    pass

#load alignment renumbering table
with open(path+"ExtraInfo/NewConversionTable.dmp",'rb') as alignment:
    table = pickle.load(alignment)
kinaseChains = table.keys() #chains that are kinases, e.g. 3COM_A
universal = table["Total"] #universal numbers (1,2,3,4,5...)



#clean up file
cmd.load(path+PDBfile,"kinase") #original object (ASU) is named kinase
cmd.remove("solvent")
cmd.remove("inorganic")
cmd.remove("organic")
cmd.set("dot_solvent", "1")

#get dimensions of structure
size_list = cmd.get_extent("kinase")
size_integers = []
for Min,Max in zip(size_list[0],size_list[1]):
    diff=Max-Min
    size_integers.append(diff)
sorted_size_integers = sorted(size_integers)
molecule_length = ((sorted_size_integers[0]/2)**2 + (sorted_size_integers[1]/2)**2)**(1/2)
print("This is the radius:", molecule_length)


#delete non-kinase domain atoms and renumber kinase domain
chains = cmd.get_chains("all")
for chain in chains:
    if not name.upper()+"_"+chain in kinaseChains: #if chain hasn't been aligned (i.e. is not kinase)
        cmd.remove("chain {}".format(chain))
        print("Removed chain {}".format(chain))
    else:        
        cmd.alter("chain {}".format(chain),"resi = str(int(resi)+10000)")
        #^solve for negative numbers that Pymol doesn't like

        chainAlign = table[name.upper()+"_"+chain] #which residues get renumbered
        univNums = [str(universal[i]) for i,residue in enumerate(chainAlign) if residue !='-']
        #^the universal numbering numbers that are present in this chain
        chainNums = [str(int(residue)+10000) for residue in chainAlign if residue !='-']
        #^the PDB file residue numbers that correspond to those universal numbers
        #(plus 10000 as that's what Pymol is holding right now)

        stored.codebook = dict(zip(chainNums,univNums))
        #^dictionary for converting to universal numbering
        start,end = int(chainNums[0]),int(chainNums[-1])
        cmd.remove("chain {} and resi :{}".format(chain,start-1))
        print("Removed chain {} residues before {}".format(chain,start-10000))
        cmd.remove("chain {} and resi {}:".format(chain,end+1))
        print("Removed chain {} residues after {}".format(chain,end-10000))

        #renumbering
        cmd.alter("chain {} and resi {}:{}".format(chain,start,end),"resi = stored.codebook[resi]")

symCodes = ['A','B','C','D','E','F','G','H','I','J','K','L','M','N','O','P','Q','R','S','T','U','V','W','X','Y','Z','0','1','2','3','4','5','6','7','8','9','a','b','c','d','e','f','g','h','i','j','k','l','m','n','o','p','q','r','s','t','u','v','w','x','y','z'] #convert pymol object name to symmetry object code
cellCodes = ['0','A','B','C','D','E','F','G','H','I','J','K','L','M','N','O','P','Q','R','S','T','U','V','W','X','Y','Z'] #different code for unit cell "coordinates" (so that -1=Z)


#add chains by symmetry operations
chains = cmd.get_chains("all")
start_molecules = cmd.get_object_list("all")
cmd.symexp("go", "kinase", '(kinase)', str(molecule_length), "1")
molecules = cmd.get_object_list("all")
print("Generated {} particles, for a total of {}".format(len(molecules)-1,len(molecules)))
print("Each has {} chains".format(len(chains)))
SASA_file = open(path+'ExtraInfo/SASAFiles/{}_SASA.txt'.format(name), 'w')
dimer_list_1 = []
#w= which initial molecule (should always be "kinase")
#x= which other molecule
#y= which chain in the ASU ("kinase" chain A,B,C...)
#z= which other chain
for w in start_molecules:
    for x in molecules:
        print("Comparing original to molecule {}".format(x))
        for y in chains:
            for z in chains:
                if w==x and y==z:
                    #would be trying to overlay domain on itself
                    continue
                #get area info
                cmd.create('dimer','/'+str(w)+'//'+str(y)+' '+'/'+str(x)+'//'+str(z))
                cmd.create('monomerA','/'+str(w)+'//'+str(y))
                cmd.create('monomerB','/'+str(x)+'//'+str(z))
                area_monomerA = cmd.get_area('monomerA')
                area_monomerB = cmd.get_area('monomerB')
                area_dimer = cmd.get_area('dimer')
                area_difference = ((area_monomerA + area_monomerB) - area_dimer)/2

                #retrieve symmetry info
                if x==w: #if looking at two chains within ASU
                    objCode = "0000" #"translation" operation in no direction
                else:
                    nameInfo = [int(x[2*i+2:2*i+4]) for i in range(4)] #symmetry info from object name
                    try:
                        objCode = symCodes[nameInfo[0]]+cellCodes[nameInfo[1]]+cellCodes[nameInfo[2]]+cellCodes[nameInfo[3]]
                    except IndexError: #i.e. we've gone beyond Pymol's codex, at which point it just uses an underscore for the symmetry operation and we can't distinguish which symmetry operation was used
                        cmd.delete('dimer')
                        continue
                #a code, like B0ZA, indicating sym operation (B=2nd operation in group), unit cell offset in x (0=0), y (Z=-1), z (A=1)


                SASA_file.write('{}-{}-{}_{}'.format(name,y,z,objCode)+' '+str(area_difference)+'\n')
                #name for this potential dimer is PDBID-ASUChain-OtherChain_Symmetry (e.g. 3com-A-B_0000 for the dimer in 3COM ASU)
                if (area_difference < 100):
                    cmd.delete('dimer')
                elif (area_difference > 10000):
                    cmd.delete('dimer') #backup for self-overlaying
                else:
                    cmd.save(path+'{}temp-{}-{}_{}.pdb'.format(name,y,z,objCode), 'dimer')
                    print("Writing file {}temp-{}-{}_{}.pdb".format(name,y,z,objCode))
                    dimer_list_1.append('{}temp-{}-{}_{}'.format(name,y,z,objCode)) 

cmd.delete('go*')
cmd.delete("kinase")
cmd.delete('monomer*')
SASA_file.close()

#rename chains
for I in dimer_list_1:
    cmd.load(path+I+'.pdb')
    rename_chains = I.split('_')[0].split('-')[-2:] #the two chain IDs in the name of the file
    print("Renaming chains for pair ", I)
    if (rename_chains[0]==rename_chains[1]): #i.e. we happen to have the same chain, one from ASU and one from symmetry
        cmd.alter('/'+str(I)+'//','chain="A"')
        cmd.alter('/'+str(I)+'/'+I[-4:]+'/A','chain="B"') #last 4 characters of I should be the segment ID for the symmetry part
    elif "A" in rename_chains:
        if "B" in rename_chains:
            cmd.alter('/'+str(I)+'//'+rename_chains[0],'chain="C"')
            cmd.alter('/'+str(I)+'//'+rename_chains[1],'chain="D"')
            cmd.alter('/'+str(I)+'//C','chain="A"')
            cmd.alter('/'+str(I)+'//D','chain="B"')
        else:
            cmd.alter('/'+str(I)+'//'+rename_chains[1],'chain="B"')
            cmd.alter('/'+str(I)+'//'+rename_chains[0],'chain="A"')
    else:
        cmd.alter('/'+str(I)+'//'+rename_chains[0],'chain="A"')
        cmd.alter('/'+str(I)+'//'+rename_chains[1],'chain="B"')
    cmd.save(path+I+".pdb",I)

cmd.alter("all",'segi=""') #removes segment names to simplify alignments
#sorting out redundant dimers
rejects = [] #dimers deemed redundant
thres = 0.1 #RMSD under which, structures are redundant
matchFile = open(path+"ExtraInfo/RejectedPairs/{}Redundancies.csv".format(name),'w')
matchFile.write("Rejected Pair,Identical Accepted Pair, RMSD\n")
for i, dimer in enumerate(dimer_list_1[:-1]): #first pair structure
    for j, otherDimer in enumerate(dimer_list_1[i+1:]): #second pair structure
        if (i in rejects) or (i+j+1 in rejects):
            continue #already marked for not using
        print("Comparing {},{}".format(dimer,otherDimer))
        cmd.align('/'+str(dimer)+'//A/', '/'+str(otherDimer)+'//A/') #RMSD if A's aligned
        if cmd.count_atoms('/'+str(dimer)+'//B/')==cmd.count_atoms('/'+str(otherDimer)+'//B/'):
            rmsd1 = cmd.rms_cur('/'+str(dimer)+'//B/', '/'+str(otherDimer)+'//B/')
            print("Found RMSD of {}".format(rmsd1))
        else:
            rmsd1=thres+1
            print("Atom counts different B to B, cannot be redundant!")
            #i.e. different # of atoms in chains, implying they could not be redundant!

        #swap chain names to check alignment in inverse (this doesn't overwrite the order in the original file, this is only changed during this Pymol session)
        cmd.alter('/'+str(dimer)+'//A/','chain="C"')
        cmd.alter('/'+str(dimer)+'//B/','chain="A"')
        cmd.alter('/'+str(dimer)+'//C/','chain="B"')
        cmd.align('/'+str(dimer)+'//A/', '/'+str(otherDimer)+'//A/') #RMSD if original AB of 1 = BA of 2
        if cmd.count_atoms('/'+str(dimer)+'//B/')==cmd.count_atoms('/'+str(otherDimer)+'//B/'):
            rmsd2 = cmd.rms_cur('/'+str(dimer)+'//B/', '/'+str(otherDimer)+'//B/')
            print("Found RMSD of {}".format(rmsd2))
        else:
            rmsd2=thres+1
            print("Atom counts different A to B, cannot be redundant!")
            #i.e. different # of atoms in chains, implying they could not be redundant!

        if (rmsd1<thres) or (rmsd2<thres):
            rejects.append(i+j+1)
            matchFile.write("{},{},{}\n".format(otherDimer,dimer,min(rmsd1,rmsd2)))

for i, dimer in enumerate(dimer_list_1):
    if i in rejects:
        print("Discarding {}.pdb".format(dimer))
        os.rename(dimer+".pdb",path+"ExtraInfo/RejectedPairs/"+dimer.replace("temp","")+".pdb")
    else:
        print("Retaining {}.pdb".format(dimer))
        os.rename(dimer+".pdb",path+"KeyData/Dimers/"+dimer.replace("temp","")+".pdb")

print("PDBID {} completed.".format(name))
matchFile.close()