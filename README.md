# TiPPeD
Consensus-making pipeline from four microbial GWAS tools: TreeWAS, POUTINE, pyseer and DBGWAS.

## Motivation
This pipeline unites four different state-of-the-art GWAS microbial tools.
It reconciles their results, in order to offer potentially better sensitivity and specificity of genotype-phenotype hits.


Our motivation ressembles that of [ensemble learning](https://en.wikipedia.org/wiki/Ensemble_learning) methods.


Indeed, we acknowledge two assumptions about the four methods:
- They are informative, in the sense that they can retrieve accurately some association signals, even from complex or _noisy_ phenotypes.
- They are sufficiently independent between one another.


Under these two assumptions, the odds of getting false positive and false negative results consensual among all methods are much lower than the same odds for any individual tool.


NB:
This holds true even if some tools are biased more towards sensitivity (low false negative rate) while others are biased towards specificity (low false positive rate).
To use an analogy, this would be similar to a cost-efficient medical screening strategy: First, submitting a large population to a *highly sensitive* screening test, then conduct for positive screening test results a *highly specific* diagnostic test to confirm or negate screening results.


## Installing TiPPeD (TODO)

## Pipeline design (TODO)

## To do:
### Documentation:
- Toy files to exemplify precisely correct input formats
- Detailed xplanation of pipeline design in README.md