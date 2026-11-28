# R package "amplicon" for amplicon data statistics and visualization in microbiome

Statistics and visualization for amplicon data in microbiome

## Examples of visualizations. 

![image](http://www.imeta.science/github/EasyAmplicon/result/Figure2.jpg)


## Main features:

- Input feature (OTU/ASV/Taxonomic) tables, metadata;
- Supports more than ten analysis methods, provides multiple visualization styles;
    - Alpha diversity: index barplot, boxplot with stat label;
    - Beta diveristy: Supported 47 distance * 8 ordination methods, output scatter plot with stat eclippse and sample label;
    - Taxonomic composition: Stackplot in samples or groups, even support bubble plot.
- Published-ready figures and tables.


## Install

Please open RStudio， and run the following code for install.

    library(devtools)
    pak::pak("microbiota/amplicon")
    # install_github("microbiota/amplicon")

## Detail

You can used it following the vignettes, we recommended use it in EasyAmplicon

- EasyAmplicon: https://github.com/YongxinLiu/EasyAmplicon

## Reference

If used this script, please cited:

[Liu, et al. 2023. **iMeta**. EasyAmplicon: An easy-to-use, open-source, reproducible, and community-based pipeline for amplicon data analysis in microbiome research.](https://doi.org/10.1002/imt2.83)

[Yousuf, et al. 2024. **iMetaOmics**. Unveiling microbial communities with EasyAmplicon: A user-centric guide to perform amplicon sequencing data analysis.](https://doi.org/10.1002/imo2.42)

[Luo, et al. 2026. **Advanced Science**. EasyAmplicon 2: Expanding PacBio and Nanopore Long Amplicon Sequencing Analysis Pipeline for Microbiome.](https://doi.org/10.1002/advs.202512447)

Copyright 2016-2027 Yong-Xin Liu <liuyongxin@caas.cn>, Tao Wen <taowen@njau.edu.cn>, Tong Chen <chent@nrc.ac.cn>

