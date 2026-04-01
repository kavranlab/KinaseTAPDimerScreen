#!/bin/bash

# Create command to select chain A
echo -e "SELECT CHAIN A\nEND" > pickA.inp

# Create command to select whole dimer
echo -e "SELECT CHAIN A B\nEND" > pickAB.inp

# Create areaimol comparison command
echo -e "DIFFMODE COMPARE\nMODE NOHOH\nSMODE OFF\nREPORT CONTACT YES RESAREA YES\nPNTDEN 10\nPROBE 1.4\nOUTPUT\nEND" > compare_area.inp

echo -e "Crystal Dimer\tBuried Area" > ExtraInfo/PairBSAVals.txt

# Looping over all files provided to script

for I in KeyData/Dimers/*.pdb
do
    # Generating a temp pdb file with just chain A
    pdbset xyzin $I xyzout testA.pdb < pickA.inp > LOG1.txt

    # Generating a temp pdb file with chain A and B
    pdbset xyzin $I xyzout testAB.pdb < pickAB.inp > LOG2.txt

    # Comparing the two temp pdb files to determine the difference between them
    areaimol xyzin testA.pdb xyzin2 testAB.pdb < compare_area.inp > LOG3.txt

    # Finding the buired area from the LOG3 file
    buried_area=$( grep 'TOTAL AREA DIFFERENCE:' LOG3.txt | tr -dc '0-9.0-9' )
    dimer=$( echo "$I" | cut -d "/" -f 3 )
    echo -e "$dimer\t$buried_area" >> ExtraInfo/PairBSAVals.txt
    cat LOG3.txt >> ExtraInfo/LogFiles/BSA_Log_file.txt
done

echo -e "\nThe buried surface area data has been saved as PairBSAVals.txt"

# Clean up
rm *.inp
rm LOG*
rm test*.pdb
rm XYZOUT
