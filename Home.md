# Design Document
## Authors: Emil Cacayan, Cian Dotson, Richa Patel

## Overview

One of the biggest forays of all branches of biology is a characterization and exploration of the different aspects of the central dogma of biology. For geneticists in particular, one of the most salient investigations both in the realm of research and clinical application is finding causality between genotype and phenotype. There are two tools most popularly used to explore this relationship: genome-wide association studies (GWAS) and transcriptome-wide association studies (TWAS). 

GWAS seeks to link molecular markers (such as SNP's or microsatellites) with a corresponding phenotypic representation with a statistical hypothesis test such as an $F$-test, and because multiple regressions are run across the entire genome, an error-corrected $p$-value is used to determine significance of a variant (Dehghan, 2018). This allows researchers to pinpoint regions of a genome that may be associated with a particular phenotype. TWAS is similar to GWAS, but rather than use phenotype as the response to run statistical analysis for significance on, TWAS uses GWAS results to associate genes/features with gene expression  (Evans et al., 2024). This allows researchers to identify associations at the gene level and to evaluate molecular mechanisms through which genetic variation affects the phenotype, increasing interpretability and makes the results of GWAS more robust in studying gene-trait associations, adding additional continuity in exploring the relationship between genotype and phenotype. 

Both GWAS and TWAS come with their own limitations - GWAS alone can open the discussion for particular regions of the genome which may be associated with complex traits, but does not provide any information about biological mechanisms and more importantly causality (Tam et al., 2019). Both GWAS and TWAS provide information linking different parts of the central dogma, but provide very little information about causality, especially for variants affected by high linkage disequilibrium (LD, variants that are highly correlated with each other) or pleiotropy (a gene associated with more than one unrelated effect) (Zhao et al., 2024). This pipeline seeks to reduce the effects of the limitations of GWAS and TWAS by testing for shared genetic signals between GWAS and QTL data using colocalization, a process by which overlapping causal variants detected in GWAS and TWAS are identified, helping to identify genes/features not only associated with a trait but also have their expression influenced by the same variants (Hukku et al., 2022). 

### References

Dehghan A. (2018). Genome-Wide Association Studies. Methods in molecular biology (Clifton, N.J.), 1793, 37–49. https://doi.org/10.1007/978-1-4939-7868-7_4

Evans, P., Nagai, T., Konkashbaev, A., Zhou, D., Knapik, E. W., & Gamazon, E. R. (2024). Transcriptome-Wide Association Studies (TWAS): Methodologies, Applications, and Challenges. Current protocols, 4(2), e981. https://doi.org/10.1002/cpz1.981

Hukku, A., Sampson, M. G., Luca, F., Pique-Regi, R., & Wen, X. (2022). Analyzing and reconciling colocalization and transcriptome-wide association studies from the perspective of inferential reproducibility. American journal of human genetics, 109(5), 825–837. https://doi.org/10.1016/j.ajhg.2022.04.005

Tam, V., Patel, N., Turcotte, M., Bossé, Y., Paré, G., & Meyre, D. (2019). Benefits and limitations of genome-wide association studies. Nature reviews. Genetics, 20(8), 467–484. https://doi.org/10.1038/s41576-019-0127-1

Zhao, S., Crouse, W., Qian, S., Luo, K., Stephens, M., & He, X. (2024). Adjusting for genetic confounders in transcriptome-wide association studies improves discovery of risk genes of complex traits. Nature genetics, 56(2), 336–347. https://doi.org/10.1038/s41588-023-01648-9

## Context
This pipeline is designed to be a user-intuitive implementation of colocalization, which can accept a number of QTL data types and GWAS data/statistics in order to determine potential molecular mechanisms and features that underlie complex traits. The test data used in this analysis seeks to colocalize GWAS data with pQTL/eQTL data in order to determine complex traits associated with cancer susceptibility (similar to a study performed by Gregga et al., 2023). However, this pipeline is designed to detect signals of cis-related elements of genes (by detecting overlapping genetic markers in a set region) in a general case (examples provided were hard-coded for an ad-hoc colocalization analysis). 

### References

Gregga, I., Pharoah, P. D. P., Gayther, S. A., Manichaikul, A., Im, H. K., Kar, S. P., Schildkraut, J. M., & Wheeler, H. E. (2023). Predicted Proteome Association Studies of Breast, Prostate, Ovarian, and Endometrial Cancers Implicate Plasma Protein Regulation in Cancer Susceptibility. Cancer epidemiology, biomarkers & prevention : a publication of the American Association for Cancer Research, cosponsored by the American Society of Preventive Oncology, 32(9), 1198–1207. https://doi.org/10.1158/1055-9965.EPI-23-0309

## Goals & Non-Goals

Goals 
* Build a pipeline to automate colocalization analysis of genes of interest from any GWAS/TWAS summary statistics + eQTL/pQTL (assuming gene or region list is given as input) 
* Code will take column name arguments to work with differently formatted GWAS and QTL data files 

Non-Goals
* Tool will look through summary stats to find the sites of interest itself
* Explore `biomaRt` tool for obtaining rsid's for SNP identification

## Proposed Solution

**Step 1: Input Data Preparation**

Inputs Required:
* List of SNPs/genes of interest (plain text or CSV format)
    * Single-column list of SNPs (rsIDs) or gene names
* QTL summary statistics (TSV or CSV)
    * Columns must include SNP ID, beta, standard error, sample size, MAF, and trait variance
* GWAS summary statistics (TSV or CSV)
    * Columns must include SNP ID, beta, standard error, sample size, MAF, and trait variance

**Step 2: Data Retrieval and Cleaning**

* Extract appropriate protein identifiers (if needed) using grep or string-matching
* Load required libraries:
    * `data.table` for data handling
    * `dplyr` for data manipulation
    * `coloc` for colocalization analysis
    * `hash` for efficient handling of nucleotide complements
* Read QTL and GWAS datasets using `fread()`
* Merge datasets (pQTL and GWAS) by matching SNP IDs
* Filter out ambiguous SNPs (A/T or C/G) using a filtering function
* Manage allele flips using `hash` for complement lookup
* Correct flipped beta values by multiplying by -1 to maintain consistent effect direction

**Step 3: Summary Statistics Formatting**

* Format GWAS and QTL data into specific list structures required by the coloc package:
    * gwascoloc: beta, variance, SNP ID, and genomic position
    * pqtlcoloc: beta, variance, sample size, MAF, and sdY (trait standard deviation)
* Implement a `plot_dataset()` function for visual quality control of data alignment

**Step 4: Single Variant Coloc Analysis `(coloc.abf)`**

* Run `coloc.abf()` to test for shared causal variants
* Capture key outputs:
    * PP.H0 (no association)
    * PP.H1 (trait 1 association)
    * PP.H2 (traint 2 association)
    * PP.H3 (distinct causal variants)
    * PP.H4 (shared causal variant)
* Implement a threshold to highlight results with PP.H4 > 0.5 as significant
* Include a sensitivity check to identify borderline cases

**Step 5: Adding LD info to data frames**

* Integrate LD information from genome data (1000 Genomes)
* Extract desired SNPs using PLINK, then load PLINK .raw data as a genotype matrix in R.
* Adjust SNP list column names to match coloc data.
* Filter ambiguous SNPs and correct flipped beta values as before

**Step 6: Multiple Variant Coloc Analysis `(coloc.susie)`**

* Run susie on each df and then run `coloc.susie()` to account for multiple causal variants in each region
    * Requires the previously formatted gwascoloc and pqtlcoloc datasets, plus the LD matrix generated from genotype data.

**Step 7: Result Compilation and Visualization**

* Create comprehensive result (single variant and multiple variants) tables that include:
    * SNP ID
    * Genomic coordinates
    * PP.H3 and PP.H4 values
* Generate `Locuscomparer` plots for significant regions (PP.H4 > 0.5)
* Organize results into structured folders

| Step                                       | Inputs                                                                                                                                                                            | Outputs                                                                                                                                                                                                                                                                  |
|--------------------------------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| Step 1: Input Data Preparation             | - List of SNPs/genes of interest (plain text or CSV)<br>- QTL summary statistics (TSV or CSV)<br>- GWAS summary statistics (TSV or CSV)                                           | - List of SNPs/genes (single-column list)<br>- Processed QTL summary data (with columns: SNP ID, beta, standard error, sample size, MAF, trait variance)<br>- Processed GWAS summary data (with columns: SNP ID, beta, standard error, sample size, MAF, trait variance) |
| Step 2: Data Retrieval and Cleaning        | - QTL and GWAS datasets<br>- Libraries: data.table, dplyr, coloc, hash<br>- SNP list for filtering (A/T or C/G)<br>- Reference list for allele flips (hash for complement lookup) | - Combined dataset (merged by SNP ID)<br>- Filtered dataset (ambiguous SNPs removed, allele flips managed, beta values corrected)                                                                                                                                        |
| Step 3: Summary Statistics Formatting      | - Formatted GWAS and QTL data<br>- plot_dataset() function for quality control                                                                                                    | - Formatted GWAS data (gwascoloc structure)<br>- Formatted QTL data (pqtlcoloc structure)                                                                                                                                                                                |
| Step 4: Single Variant Coloc Analysis      | - Formatted GWAS and QTL data (gwascoloc and pqtlcoloc)<br>- coloc.abf() function for testing shared causal variants                                                              | - Coloc analysis results (PP.H0, PP.H1, PP.H2, PP.H3, PP.H4 values)<br>- Thresholded results (PP.H4 > 0.5 marked as significant)                                                                                                                                         |
| Step 5: Adding LD Info to Data Frames      | - PLINK .raw genotype data (from 1000 Genomes)<br>- SNP list for matching                                                                                                         | - Dataset with integrated LD info (from genotype matrix)<br>- Filtered dataset (ambiguous SNPs and flipped beta values corrected)                                                                                                                                        |
| Step 6: Multiple Variant Coloc Analysis    | - Formatted GWAS and QTL data (gwascoloc and pqtlcoloc)<br>- LD matrix from genotype data                                                                                         | - Multiple variant coloc analysis results (coloc.susie)                                                                                                                                                                                                                  |
| Step 7: Result Compilation & Visualization | - Coloc analysis results (single and multiple variants)<br>- Locuscomparer plots for significant regions (PP.H4 > 0.5)<br>- Folder structure for results                          | - Comprehensive result tables (including SNP ID, genomic coordinates, PP.H3, PP.H4 values)<br>- Locuscomparer plots for significant regions<br>- Organized result folders                                                                                                |

## Milestones

| **Week** | **Day**  | **Deadlines**                                                                         | **Group Tasks**<br>                                                              | **Cian**                                   | **Emil**                                                                                                                                                                                                                                                                                                                                                                                        | **Richa**                                                                                                   |
|----------|----------|---------------------------------------------------------------------------------------|----------------------------------------------------------------------------------|--------------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|-------------------------------------------------------------------------------------------------------------|
| Week 1   | March 17 | Design Document<br> Initial Group Presentation                                        | Research<br> Create Design Document<br> Create Presentation                      | Exploratory Analysis (6, 7)<br> PowerPoint | Exploratory Analysis (4, 5)<br> **Design Document:**<br> - Overview<br> - Context                                                                                                                                                                                                                                                                                                               | Exploratory Analysis (1, 2, 3)<br> **Design Document:**<br> - Goals & Non-Goals<br> - Proposed Solution     |
| Week 2   | March 24 | Repo Check #1 **(DUE 5:30)**<br> Split Responsibilities                               | Upload `R`Script to Repo<br> Download Data/Dependencies<br> Begin Implementation | **Finish the following tasks for multi-variant colocalization:**<br> - Construct multi-variant model using `runsusise`<br> - Calculate posterior probabilities using `coloc.susie`<br> - Visualize the SNP associations of the surrounding SNPs using `locuscompareR` | **Complete following tasks for coloc single causal variant:**<br> - Commit initial `R`Script to GitHub.<br> - Create *ad hoc* inputs for `coloc.abf()`.<br> - Further study about Approximate Bayes Factor (ABF).<br> - Decide where/how to store outputs from `coloc.abf()`.<br> - Finish implementation of single variant assumption analysis.<br> - Start next week's work if there is time. | Run through sample pipeline<br> Work on adding flags for GWAS data<br> Progress Presentation (Sections TBD) |
| Week 3   | March 31 | 5-Min Progress Presentation                                                           | Work on Presentation<br> Continue Implementation                                 |- Understand Bayesian Factors in SUSIE models<br> - See if R Package `biomaRt` can help collect rsids | **Complete the following tasks for linkage disequilibrium:**<br> - Commit initial `R`Script to GitHub.<br> - Research about linkage disequilibrium matrix (specifically file format).<br> - Clean up sample code, test with different inputs.<br> - Explore `plink` flags.<br> - Work on Progress Presentation<br> - Finish implementation of linkage disequilibrium info.                      | Work on handling for Gtex vs. ERIC for QTL inputs<br> Test handling for different data types                |
| Week 4   | April 7  | Repo Check #2 **(DUE 5:30)**<br> Easter Break (No Class)                              | Finish Implementation                                                            |- Work on implementing a results directory<br> - Develop an Rmarkdown to help testers compare output| **Complete following tasks for pipeline:**<br> - Start working on `README.md`.<br> - Decide on arguments/configs.<br> - Begin debugging/testing/exploring and I/O of different modules of the pipeline.<br> - Consolidate `wrapper.py`.<br> - Decide on directory structure.<br> - Debug                                                                                                        | Finalize script, test with multiple gene inputs<br> Progress Presentation & Rough App Note (Sections TBD)   |
| Week 5   | April 14 | 5-Min Progress Presentation **(DUE 2:30 PM)** Rough Draft App Note **(DUE 10:00 PM)** | Testing/Debugging<br> Work on Presentation<br> Work on Application Note          |  - Finalize `visualize.Rmd` to accept both SVA and MVA Results <br> - Make `locuscomparer.R` compatible with multiple genes                                          | **Complete following tasks for pipeline:**<br> - Start working on `README.md`.<br> - Decide on arguments/configs.<br> - Begin debugging/testing/exploring and I/O of different modules of the pipeline.<br> - Consolidate `wrapper.py`.<br> - Debug.<br> **Complete other tasks:**<br> - Application Note<br> - Presentation<br>                                                                | Test compiled script & debug<br> Final Presentation & App Note (Sections TBD)                               |
| Week 6   | April 21 | Repo Check #3 **(Due 5:30 PM)**                                                       | Testing/Debugging<br> Work on Presentation<br> Work on Application Note          | - Polish `coloc_construct()` function <br> - Finish App Note and Presentation                                             | **Complete following tasks for pipeline:**<br> - Start working on `README.md`.<br> - Decide on arguments/configs.<br> - Begin debugging/testing/exploring and I/O of different modules of the pipeline.<br> - Consolidate `wrapper.py`.<br> - Debug.<br> - Finalize commits to GitHub.                                                                                                          | Test compiled script & debug<br> Final Presentation & App Note (Sections TBD)                               |
| Week 7   | May 2    | **ALL DUE 4:00 PM:**<br> Final Presentation Project Code<br> Final Application Note   | Present                                                                          | Present                                    | Present                                                                                                                                                                                                                                                                                                                                                                                         | Present                                                                                                     |