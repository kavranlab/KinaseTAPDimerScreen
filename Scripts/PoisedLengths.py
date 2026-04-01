import numpy as np, pandas as pd, os

#paths
pathToLogs = 'ExtraInfo/LogFiles/PoisedSLURM/'

alllogs = os.listdir(pathToLogs) #list of all log files

data = {} #will hold all data

for log in alllogs:
    with open(pathToLogs+log) as logfile:
        lines = logfile.readlines()
        filename = ''
        Adist = 0.0
        Bdist = 0.0
        Amax = 0.0
        Bmax = 0.0
        Apotential = True
        Bpotential = True
        for line in lines:
            if "Read file" in line:
                assert(not filename)
                filename = line.split()[-1][:-1] #gets the filename
            if "unpoised" in line: #indicates we did the calculation but it was too far away
                sep = line.split()[-1].split('>')
                if line[0]=='A':
                    assert(not Adist and not Amax)
                    Adist = float(sep[0][1:]) #the calculated distance of the A activation loop anchors to the catalytic site
                    Amax = float(sep[1][:-2]) #the max AL length allowed
                elif line[0]=='B':
                    assert(not Bdist and not Bmax)
                    Bdist = float(sep[0][1:])
                    Bmax = float(sep[1][:-2]) #the max AL length allowed
            if "is poised" in line: #indicates we did the calculation and it was accepted
                sep = line.split()[-1].split('<')
                if line[0]=='A':
                    assert(not Adist and not Amax)
                    Adist = float(sep[0][1:]) #the calculated distance of the A activation loop anchors to the catalytic site
                    Amax = float(sep[1][:-1]) #the max AL length allowed
                elif line[0]=='B':
                    assert(not Bdist and not Bmax)
                    Bdist = float(sep[0][1:])
                    Bmax = float(sep[1][:-1]) #the max AL length allowed
            if "not poised" in line: #indicates we never did the actual calculation because too far away in straight line distance
                sep = line.split()[-1].split('<')
                if line[0]=='A':
                    assert(not Adist and not Amax)
                    Apotential=False
                    Amax = float(sep[0][1:])
                    Adist = float(sep[1][:-1]) 
                elif line[0]=='B':
                    assert(not Bdist and not Bmax)
                    Bpotential=False
                    Bmax = float(sep[0][1:])
                    Bdist = float(sep[1][:-1])
        

        data[filename]={"Adist":Adist,"Amax":Amax,"Apotential":Apotential,"Bdist":Bdist,"Bmax":Bmax,"Bpotential":Bpotential}



frame = pd.DataFrame.from_dict(data).T
frame.to_pickle("ExtraInfo/PoisedDistances.pkl") #saves this dataframe for other analyses