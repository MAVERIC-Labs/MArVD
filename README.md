# README #
Usage$ python MarVD.py -i your_annotation_file -s keyword_file --percArchaeal 0.## --bitScoreNotArchaeal ### --percPfam 0.## --bitScoreArchaeal ## --percVStrongArchaeal 0.## --percStrongArchaeal 0.## --percWeakArchaeal 0.## > out

Required input
-i input detailed orf annotation file from metavir II
-s archaeal virus keyword list, one word per line

Optional
--percArchaeal Percent of genes required to have a match against an archaeal virus. default = 0.33
--bitScoreNotArchaeal BLAST bit score for sequences. default = 175
--percPfam Percent of genes requiring Pfam match that are > bitScoreNotArchaeal. default = 0.17
--bitScoreArchaeal BLAST bit score for sequences with >percArchaeal genes. default = 70
--percVStrongArchaeal Percent of genes required to have a highest confidence match against an archaeal virus. default = 0.9
--percStrongArchaeal Percent of genes required to have a high confidence match against an archaeal virus. default = 0.666
--percWeakArchaeal Percent of genes required to have a high confidence match against an archaeal virus. default = 0.4


This repository is meant to facilitate access to MArVD (Metagenome Archaeal Virus Detector), published in the Vik et al. 2017 paper "Putative archaeal viruses from the mesopelagic ocean"

This is the first iteration of MArVD.
MArVD in its current state takes as an input the detailed orf annotations file from metavir II, as well as a list of archaeal virus keywords which is provided in this repository.

The output is multiple categories, summarized in the manuscript, containing lists of detailed orf annotations in the same format as the input metavir II containing only those contigs which satisfy the thresholds detailed in the manuscript  

For questions please contact Dean Vik at vik.1@osu.edu