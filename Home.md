# Design Document
## Authors: Emil Cacayan, Cian Dotson, Richa Patel

## Overview

One of the biggest forays of all branches of biology is a characterization and exploration of the different aspects of the central dogma of biology. For geneticists in particular, one of the most salient investigations both in the realm of research and clinical application is finding causality between genotype and phenotype. There are two tools most popularly used to explore this relationship: genome-wide association studies (GWAS) and transcriptome-wide association studies (TWAS). 

GWAS seeks to link molecular markers (such as SNP's or microsatellites) with a corresponding phenotypic representation with a statistical hypothesis test such as an $F$-test, and because multiple regressions are run across the entire genome, an error-corrected $p$-value is used to determine significance of a variant (Dehghan, 2018). This allows researchers to pinpoint regions of a genome that may be associated with a particular phenotype. TWAS is similar to GWAS, but rather than use phenotype as the response to run statistical analysis for significance on, TWAS uses GWAS results to associate genes/features with gene expression  (Evans et al., 2024). This allows researchers to identify associations at the gene level and to evaluate molecular mechanisms through which genetic variation affects the phenotype, increasing interpretability and makes the results of GWAS more robust in studying gene-trait associations, adding additional continuity in exploring the relationship between genotype and phenotype. 

Both GWAS and TWAS come with their own limitations - GWAS alone can open the discussion for particular regions of the genome which may be associated with complex traits, but does not provide any information about biological mechanisms and more important causality (Tam et al., 2019). Both GWAS and TWAS provide information linking different parts of the central dogma, but provide very little information about causality, especially for variants affected by high linkage disequilibrium (LD, variants that are highly correlated with each other) or pleiotropy (a gene associated with more than one unrelated effect) (Zhao et al., 2024). This pipeline seeks to reduce the effects of the limitations of GWAS and TWAS by testing for shared genetic signals between GWAS and QTL data using colocalization, a process by which overlapping causal variants detected in GWAS and TWAS are identified, helping to identify genes/features not only associated with a trait but also have their expression influenced by the same variants (Hukku et al., 2022). 

### References

Dehghan A. (2018). Genome-Wide Association Studies. Methods in molecular biology (Clifton, N.J.), 1793, 37–49. https://doi.org/10.1007/978-1-4939-7868-7_4

Evans, P., Nagai, T., Konkashbaev, A., Zhou, D., Knapik, E. W., & Gamazon, E. R. (2024). Transcriptome-Wide Association Studies (TWAS): Methodologies, Applications, and Challenges. Current protocols, 4(2), e981. https://doi.org/10.1002/cpz1.981

Hukku, A., Sampson, M. G., Luca, F., Pique-Regi, R., & Wen, X. (2022). Analyzing and reconciling colocalization and transcriptome-wide association studies from the perspective of inferential reproducibility. American journal of human genetics, 109(5), 825–837. https://doi.org/10.1016/j.ajhg.2022.04.005

Tam, V., Patel, N., Turcotte, M., Bossé, Y., Paré, G., & Meyre, D. (2019). Benefits and limitations of genome-wide association studies. Nature reviews. Genetics, 20(8), 467–484. https://doi.org/10.1038/s41576-019-0127-1

Zhao, S., Crouse, W., Qian, S., Luo, K., Stephens, M., & He, X. (2024). Adjusting for genetic confounders in transcriptome-wide association studies improves discovery of risk genes of complex traits. Nature genetics, 56(2), 336–347. https://doi.org/10.1038/s41588-023-01648-9

## Context
This pipeline is designed to be a user-intuitive implementation of colocalization, which can accept a number of QTL data types and GWAS data/statistics in order to determine potential molecular mechanisms and  features that underly complex traits. The test data used in this analysis seeks to colocalize GWAS data with pQTL/eQTL data in order to determine complex traits associated with cancer susceptibility (similar to a study performed by Gregga et al., 2023). However, this pipeline is designed to detect cis-related elements of genes (by detecting overlapping genetic markers in a set region) in a general case (examples provided were hard-coded for an ad-hoc colocalization analysis). 

### References

Gregga, I., Pharoah, P. D. P., Gayther, S. A., Manichaikul, A., Im, H. K., Kar, S. P., Schildkraut, J. M., & Wheeler, H. E. (2023). Predicted Proteome Association Studies of Breast, Prostate, Ovarian, and Endometrial Cancers Implicate Plasma Protein Regulation in Cancer Susceptibility. Cancer epidemiology, biomarkers & prevention : a publication of the American Association for Cancer Research, cosponsored by the American Society of Preventive Oncology, 32(9), 1198–1207. https://doi.org/10.1158/1055-9965.EPI-23-0309

### References

## Goals & Non-Goals

Goals 
* Build a pipeline to automate colocalization analysis of genes of interest from GWAS/TWAS (assuming gene or region list is given as input) 
* Code will take column name arguments to work with differently formatted GWAS and QTL data files 

Non-Goals
* Tool will look through summary stats to find the sites of interest itself

## Proposed Solution

Walk through a user experience to formalize your solution. Feel free to include many sub-sections and diagrams. Diagrams can include hand-drawn pics you take a photo of with your phone. This doesn’t have to be fancy. Flowchart symbols may be useful, but not required. Provide a big picture first, then fill in lots of details. Aim for a world where you can write this, then take a vacation off the grid, and another member of the team can just read it and implement the solution as you described.This section will vary based upon the type of solution you are developing. For instance, database development would include lists of tables and data stored. A web interface would focus on the page(s) to be developed and walk-through a ‘typical’ user (use case). For analysis pipelines, walk through the steps of the analysis; existing tools used must be listed with their dependencies and careful attention must be paid to inputs/outputs of existing tools. Tasks should be ranked in order of their importance. This will help you set your milestones and determine what tasks should be tackled first.

## Milestones

| **Week** | **Day**  | **Deadlines**                                                                                 | **Cian**                                 | **Emil**                                          | **Richa**                                                            |
|----------|----------|-----------------------------------------------------------------------------------------------|------------------------------------------|---------------------------------------------------|----------------------------------------------------------------------|
| Week 1   | March 17 | Design Document<br> Initial Group Presentation                                                | Exploratory Analysis (6,7)<br>PowerPoint | Exploratory Analysis (4,5)<br> DD: Overview, Context | Exploratory Analysis (1,2,3)<br>DD: Goals/Non-Goals, Proposed Solution |
| Week 2   | March 24 | Repo Check #1 (**DUE 5:30**)<br>Split Responsibilities                                        | Work on Pipeline<br>Work on Presentation | Work on Pipeline<br>Work on Presentation          | Work on Pipeline<br>Work on Presentation                             |
| Week 3   | March 31 | 5-Min Progress Presentation                                                                   | Work on Pipeline                         | Work on Pipeline                                  | Work Pipeline                                                        |
| Week 4   | April 7  | Repo Check #2 (**DUE 5:30**)<br>Easter Break (No Class)                                       | Work on Presentation + App Note          | Work on Presentation + App Note                   | Work on Presentation + App Note                                      |
| Week 5   | April 14 | 5-Min Progress Presentation (**DUE 2:30**)<br>  Rough Draft App Note (**Due 10:00 PM**)       | Present + Final Presentation             | Present + Final Presentation                      | Present + Final Presentation                                         |
| Week 6   | April 21 | Repo Check #3 (**DUE 5:30**)                                                                  | Test Pipeline                            | Test Pipeline                                     | Test Pipeline                                                        |
| Week 7   | May 2    | **All DUE 4:00 PM:**<br> Final Presentation<br> Final Project Code<br> Final Application Note | Present                                  | Present                                           | Present                                                              |