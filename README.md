# Script & Data Availability

All scripts used to identify trans-autophosphorylation compatible dimers, as well as the final dimers identified.

## Description of files & scripts in this repository


### KeyData/InputFiles
This folder contains the three data files used by the pipeline: 
* __Human-PK-alignment.fasta__ is the human protein kinase domain alignment created by Modi & Dunbrack (2019).
* __KLIFS_export071723.csv__ is a download of all human kinase domain structures from the KLIFS database (klifs.net, Kanev et al. 2021).
* __kinhubNames.csv__ is a table for corresponding Uniprot ID codes to groups and kinase names, derived from kinhub.org.

### Scripts
This folder contains all scripts necessary to identify trans-autophosphorylation compatible dimers. In order of use:

* readAlign.py: Reads the MSA from 'Human-PK-alignment.fasta'
and converts to a Python-friendly format for later scripts

* Quick_PyMol.py: Pymol script used by later scripts to extract crystal lattice information (space group & dimensions)

* filterPDBs.py: Script which takes in download from KLIFS database,
identifies which structures are of true eukaryotic kinases and are crystal structures, and downloads key data (PTMs and crystal symmetries). Produces both a pickled table of all processed structures (UnfilteredStructures.pkl) and of only those approved by the above criteria (FilteredStructures.pkl)

* idUnique.py: Takes filtered list of structures from filterPDBs.py, and
for each unique crystal form,
identifies redundant structures as belonging to the same space group,
with sufficiently similar dimensions according to LCV and subsequent clustering. Outputs a list of PDBIDs and kinase names, each of a "unique" structure with preference for the highest-resolution, and a table indicating which structures are clustered together. This was used to generate _Supplemental Table 1_.

* chainAlign.py: For each structure identified by idUnique.py, identifies the corresponding kinase domain sequence from the MSA and prepares a lookup table to enable renumbering of each chain to correspond to the MSA numbering.

* PairGen.sh: SLURM script for batching pair generation for each unique structure. If rerun, the `array` parameter must be set to correspond to the number of unique structures.

* pairGenWrapper.py: Wrapper to execute pairGen.py (a Pymol script) on a list of PDBIDs.

* pairGen.py: Pymol script which renumbers each chain according to the MSA numbering, removes all non-kinase domain residues, and output all non-redundant *pair* files
(i.e., pairs of kinase domains with a nonneglibigle buried surface area). Generates tables indicating which contacts were deemed reduntant and the calculated solvent-accesible surface area difference upon dimerization.

* buriedarea.sh: using CCP4 *areaimol*, calculates the buried surface area between dimers.

* potentiallypoised.py: Filters out dimers which cannot be poised for autophosphorylation, based on straight-line distance and ignoring space occupied by protein. Also identifies the C- and N-terminal anchor points of the activation loop if residues prior to DFG or after APE are unstructured.

* Poised.sh: SLURM script for batching the poised calculation for each pair. If rerun, the `array` parameter must be set to correspond to the number of  pairs.

* poised.py: Finds path for each activation loop into the catalytic site of the other (if not already ruled out by potentiallypoised.py). Sorts pairs as either unpoised pairs, or poised pairs which are written out with calculated paths to a new PDB file in ExtraInfo/poisedDimerPaths.

* PoisedLengths.py: Scrapes poised.py log files to identify the calculated AL lengths and add them to the poised decisionmaking data table

* potentialVsBSA.py: Compiles all data collected thusfar (BSA, phosphorylation state, poisedness) to sort pairs as dimers consistent with trans-autophosphorylation. These dimers are stored in KeyData/FinalDimers. Also sorts out heterodimers to a separate table.