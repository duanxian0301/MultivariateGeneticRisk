# Blood cell phenotypic and genetic architecture

This repository contains custom analyses for *Recapitulating blood cell phenotypic architecture and extending genetic association discovery from GWAS summary statistics*. The workflow estimates joint SNP effects for 17 INTERVAL genetic dimensions and conducts primary inference on nine prequalified axes.

## Figures from frozen source data

Install the dependencies in requirements-figures.txt in an isolated Python environment. From the repository root set INTERVAL_ARTIFACT_ROOT to the unpacked source data directory with subdirectories Figure_2_to_6_and_Supp_1_to_4 and Plotting_inputs. Set INTERVAL_FIGURE_OUTPUT to a writable directory separate from input data. Default paths are data and generated_figures. Run python render_figures.py. Figure 3 uses the complete compressed HM3 plotting input. Figure 1 is author artwork.

## Analysis workflow

Consult analysis_order.tsv for code and data_sources.tsv for external inputs. Use reference_paths.tsv for configurable reference paths. R scripts use INTERVAL_CODE_ROOT to resolve shared code. Some scientific artifact names are preserved for compatibility. Work in a separate analysis workspace and stage required inputs before running these scripts.

1. Assemble and harmonize Astle INTERVAL-only and Akbari Sysmex trait GWAS on GRCh37.
2. Estimate joint genetic covariance with European LD scores and shared delete-blocks.
3. Fit and assess the stability of the genetic factor models. Use the frozen 17-path measurement model for multivariate association.
4. Calculate SNP-specific joint fixed-measurement DWLS effects. Check against GenomicSEM on the technical subset.
5. Compare compositions and common-SNP effects with published phenotypic factors. Compare aligned PCA fixed scores as a separate benchmark.
6. Apply European LD clumping and bidirectional overlap rules to association yields.
7. Evaluate external single-trait support and signed-template correspondence.
8. Compare frozen external polygenic score association indices under matched scores and LD sensitivities.
9. Assess disease associations and published disease-region evidence for additional clumps.
10. Regenerate figures using the checked source data.

The manuscript records LDSC v1.0.1 (Python 3 port), GenomicSEM v0.0.5, psych, Matrix and GPArotation, with R, Python and C++. The packaged figures and outputs are reference results. A clean-checkout analysis run and some upstream input adapters require completion and verification. The figure workflow was smoke-tested from frozen source tables. A full clean-checkout run from the original GWAS has not been performed.


## License and data access

The project code is available under the MIT License. This licence covers the code in this repository. Upstream tools and externally sourced input data are governed by their own terms. Use the original providers in data_sources.tsv to obtain consortium GWAS and LD resources. Publication source data and derived data are separate from the software archive. Add the version DOI to citations after the archive is verified.
