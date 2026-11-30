# Post-WGD evolution in New Zealand *Azorella*

Analysis scripts for the manuscript on genomic, cellular and ecological variation across ploidy levels in New Zealand *Azorella*.

| Folder | Analysis | Original scripts |
| --- | --- | --- |
| [01_HybSeq_recovery](01_HybSeq_recovery/) | PacBio read lengths, HybPiper recovery across sequencing datasets, and homoeolog recovery | `Weixuan_Ch4_ASTRALTree.R`, `Weixuan_Ch4_ASTRALTree_correlateion.R` |
| [02_Genome_size](02_Genome_size/) | Genome size estimation and comparison across ploidy levels | `GenomesizeEstimation.R` |
| [03_Stomatal_traits](03_Stomatal_traits/) | Stomatal size and density summaries and comparisons | `Weixuan_stomatatriats.R` |
| [04_Occurrences_and_niche_models](04_Occurrences_and_niche_models/) | Occurrence cleaning, environmental layer selection, Maxent modelling and niche comparisons | `01Weixuan_PointFiltering.R` |
| [05_Trait_associations](05_Trait_associations/) | Trait associations and phylogenetic comparative analysis | `Weixuan_PGSL.R` |

The folder numbers follow the manuscript topics. Each script's `library()` calls identify its R package dependencies. These analysis scripts use input tables, rasters and trees from the thesis workflow. Set the working directory to the corresponding input folder and review the input and output paths before running.

The niche-modelling script reads `Azorella.point.filtered.csv`. The 11 mainland taxa used in the models represent 1,120 records from that table. The separate range-filtered notebook export belongs to a different occurrence workflow.

This draft contains analysis code only. Reproducing the results requires the corresponding inputs and software versions. The scripts have not been run from a clean checkout.
