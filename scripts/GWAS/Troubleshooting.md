# All our error codes, with some troubleshooting tips:

## "Error 10: Preprocessing.R script failed!"
Probable cause: 

## "Error 2x: Part of the Computing_GWAS.sh script failed!"

### One of the four GWAS tools did not run cleanly (Should also output one of the following errors:
- "Error 21: Running DBGWAS failed!"
- "Error 22: Running treeWAS failed!"
- "Error 23: Running POUTINE failed!"
- "Error 24: unitig-caller (pyseer step 1) failed!"
- "Error 25: gzip of pyseer k-mers (pyseer step 2) failed!"
- "Error 26: phylogeny_distance.py (pyseer step 3) failed!"
- "Error 27: pyseer LMM computation (pyseer step 4) failed!"
- "Error 28: pyseer annotation (pyseer step 5) failed!"

## "Error 30: GRanges.R script failed!"

## "Error 40: Parsing_output.R script failed!"

## "Error 50: Ranking_parsed.R script failed!"