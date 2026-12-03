# TiPPeD
Consensus-making pipeline from four microbial GWAS tools: TreeWAS, POUTINE, pyseer and DBGWAS.

## Motivation
This pipeline unites four different state-of-the-art GWAS microbial tools.
It reconciles their results, in order to offer potentially better sensitivity and specificity of genotype-phenotype hits.


Our method is (very loosely) inspired by [ensemble learning](https://en.wikipedia.org/wiki/Ensemble_learning) methods.


We acknowledge two assumptions about the four GWAS methods:
- They are informative, in the sense that they can retrieve accurately some association signals, even from complex or _noisy_ phenotypes.
- They are sufficiently independent between one another in order for this information not to be fully redundant.

Under these two assumptions, the odds of getting false positive and false negative results consensual among all methods are much lower than the same odds for any individual tool.


NB:

This holds true even if some tools are biased more towards sensitivity (low false negative rate) while others are biased towards specificity (low false positive rate).

To use an analogy, this would be similar to a cost-efficient medical screening strategy: First, submitting a large population to a *highly sensitive* screening test, then conducting (only for positive screening test results) a *highly specific* diagnostic test to confirm or negate screening results.


## Installing TiPPeD

Requires a prior functioning installation of *Docker* and ... that should be it!

You can download the archive of the Docker image [here](). #TODO upload .tar on a server.

Then run:

```
docker load TiPPeD.tar
```

## Pipeline design (TODO)

## Docker volumes for input and output

Example shell script to launch TiPPeD docker (all user-provided paths should be absolute):

```
#!/bin/bash

input_folder_path=""
fastas_folder_path=""
output_folder_path=""
parameters_file=""
date_run=$(date '+%y-%m-%d_%Hh%M')

docker run \
	-v ${input_folder_path}:/data \
	-v ${fastas_folder_path}:/fastas \
	-v ${output_folder_path}:/output \
	--name "TiPPeD_${date_run}" \
	tipped:latest \
	/scripts/run_TiPPeD.sh ${parameters_file}
	# Alternatively 'run -it [-v options] tipped:latest /bin/bash' to explore the Docker, or launch a manual run.
```

We advise 'naive' users not to the *--rm* flag before getting familiar with our pipeline.
This allows exploring files inside the container in case errors happen during the run.


Parameters.md contains instructions on expected data formatting.

The following 'folder tree' lists default names, which can be modified in the parameters file (*Parameters.md* by default).
A custom path to parameters file (relative to the Docker's filesystem) can be given as an optional argument to run_TiPPeD.sh.

Strain IDs should be consistent between phenotype, variants and tree files.

Files are expected to be organised as such:

```
 input_folder/ ¤
 ├── Parameters.md *
 ├── phenotype.tsv
 ├── variant_matrix.tsv +
 ├── variant_map.tsv
 ├── tree.newick +
 ├── ref_genome.fa
 ├── ref_genome.gff
 └── ref_features.fa
 fastas_folder/ ¤
 ├── Strain1.fa +
 ├── Strain2.fa +
 ├── ...
 └── StrainX.fa +
 output_folder/ ¤

*: Our scripts expect the file containing all arguments to be named ├── Parameters.md. 
¤: Folders to be mounted on Docker volumes.
+: Strain IDs provided in the first column of ├── phenotype.tsv should match with:
	- Columns in the variant matrix file,
	- Tip labels in the phylogenetic tree,
	- Fasta file names.
```

## To do:
### Documentation:
- Toy files to exemplify correct input formats.
- Detailed explanation of pipeline design in README.md.

### Implementing features
- Minor Allele Frequency (MAF) filter
- Phenotype permutations: random_pheno parameter