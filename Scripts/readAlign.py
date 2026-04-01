import pickle

#variables
pathToFASTA = "KeyData/InputFiles/Human-PK-alignment.fasta" #where the alignment is


f = open(pathToFASTA)
filetxt = f.read()
f.close()

lines = filetxt.split('>')[1:] #split into entries

heads = [line[:line.index('\n')] for line in lines] #isolate header of entry
sequences = [line[line.index('\n'):].replace('\n','') for line in lines] #isolate aligned sequence of entry

resis = [head.split()[0].split('/')[1] for head in heads] #residue ranges
uniIDs = [head.split()[-1] for head in heads] #UniProt ID

aligns = {} #will hold alignment info accessible by uniprot ID
for i, myID in enumerate(uniIDs):
    newitem = {
        'resis' : resis[i],
        'sequence' : sequences[i],
        'head' : heads[i]
    }
    if myID+'-2' in aligns.keys():
        print("Error: alignment provides more than 2 kinase doman sequences for a Uniprot ID") #lets me know if somehow there's a case where there are 3 kinase domains present
    if myID in aligns.keys():
        aligns[myID+'-2'] = newitem #secondary kinase domain
    else:
        aligns[myID] = newitem

f = open('ExtraInfo/pyAlignsExpanded.dmp','wb')
pickle.dump(aligns,f)
f.close()