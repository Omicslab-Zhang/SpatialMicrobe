# Validation

## Optional downstream plots

After running the standalone SMAS quick start, activate the plotting environment and run `Rscript examples/downstream/check.R` from the repository root. It exercises all eight modules, checks 6/18 and 0/18 positive spots in the synthetic groups, re-applies the strict score cutoff using the full matrix, and runs the cluster-membership association and microbial-only tracks and correlations. A QC regression checks a retained all-zero feature and a matrix with no retained features.

The plotting workflow was also checked locally with six released microbial features, four genes and 2,147 eligible spots from GSM6339636. With the same spot set and Fibroblast target as the database, Fusobacterium detection was 860/2,147. The two adjusted rank correlations were 0.116189 for detection and 0.052170 for counts among the 860 positive spots. The corresponding cluster 0 and cluster 1 detection fractions were 132/400 and 213/335.

## Standalone SMAS

The synthetic quick start contains 36 in-tissue bins and three microbial features. With 300 permutations, seed 42 and `SMAS_pos_raw > 0`, the score table contains all three features and the filtered matrix retains only `clustered`. Its score is approximately 0.995. The row-major TSV, transposed CSV and full-workflow positional whitelist entry points produce identical results on this example. A matrix with a missing coordinate fails with an explicit missing-ID error.

## Full Space Ranger input

The workflow ran on the complete Space Ranger BAM for GSM7134911, using the study's CHM13 and PlusPF indexes and its taxon exclusion tables. All matrices below use the 3,599 filtered Space Ranger barcodes.

| Check | Observed |
|---|---:|
| BAM records | 11,434,710 |
| Reads retained by the CB/UB and homopolymer filter | 4,801,816 |
| Reads retained after CHM13 subtraction | 4,792,737 |
| Kraken2-classified reads | 6,009 |
| Species in the named matrix | 11 |
| Genera in the named matrix | 9 |
| Genera passing the default SMAS filter | 1 |

The 11 species and 9 genera matched the historical count matrices across the filtered barcodes after aligning matrix axes. The 29 SMAS result fields matched the original implementation with seed 42 and 300 permutations. The CSV also includes `Sample_ID`, for 30 columns in total. The filtered-barcode HDF5 fallback and headerless tissue positions reader reproduced the standard inputs.

## PathSeq and SMTa

A 96-record BAM subset from GSM7134911 exercised both classification commands and their downstream matrix and SMAS rules. It included 48 read names from historical SMTa hits and 48 other real records. PathSeq produced a valid empty result at the study's 60-base minimum clipped length. An additional 45-base test produced five unambiguous UMIs across four genera. SMTa used one volume of the local nt database and produced a valid empty result on the subset.

For nonempty results, the SMTa counter reproduced all 84 unambiguous UMIs across 14 taxids from the archived complete-nt BLAST output on GSM7134911. The PathSeq counter reproduced the archived nonempty GSM7421782 matrix across two genera, two spots and two UMIs.

The tests used Snakemake 7.32.4, Kraken2 2.1.3, Bowtie2 2.5.4, GATK 4.3.0.0 and BLAST+ 2.15.0. PathSeq passed with OpenJDK 8 (1.8.0_412). The bundled Spark failed with Java 17 and Java 11 during this test. [Run a small BAM](docs/full-workflow.md#pathseq-and-smta-on-a-small-bam)

Micromamba 2.3.3 resolved the complete `environment.yml` in a Linux dry run with strict channel priority. Sample tests used the existing installations on the test server.

## Optional cell-type deconvolution

The synthetic reference example has four labelled cells, two cell types and 36 spots. Each bin `bin_i_j` mixes the reference means for `i−1` fibroblasts and `6−j` epithelial cells. The integration check recovers the known fibroblast fraction in all 35 nonempty bins to within 1e−8. The empty bin retains a missing fraction and is excluded from analysis 7. Reimporting the table with its rows reversed and the empty bin omitted reproduces both the spot-level inputs and the association statistics. A separate gzip-compressed 10x MEX check reproduced the TSV fractions after reordering both axes and adding a non-RNA feature. A rank-deficient reference was rejected. These are implementation checks on synthetic mixtures.

After the SMAS quick start, run `conda run -n spatialmicrobe-plots Rscript examples/downstream/check.R` to repeat the downstream integration checks.
