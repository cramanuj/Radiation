# Radiation: Isoform-aware differential expression and gene-set analysis

**Statistical methods for detecting transcript-specific responses to radiotherapy in paired transcriptomic data**

This repository accompanies the 2016 bioRxiv preprint by **Chaitanya R. Acharya, Kouros Owzar, Janet K. Horton and Andrew S. Allen**, which introduces two related score-test methods for identifying radiation-associated changes in gene expression and biological pathways without first collapsing transcript isoforms to a single gene-level expression value.

[Preprint (bioRxiv)](https://doi.org/10.1101/086322) · [Full preprint PDF](https://www.biorxiv.org/content/10.1101/086322v1.full.pdf) · [Supplementary methods](./supplementary_material.pdf) · [Public dataset (GSE65505)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65505)

## Contents

- [Scientific motivation](#scientific-motivation)
- [Statistical framework](#statistical-framework)
- [Simulation studies](#simulation-studies)
- [Application to breast cancer](#application-to-breast-cancer)
- [Repository contents](#repository-contents)
- [Reproducibility and future development](#reproducibility-and-future-development)
- [Citation](#citation)

## Scientific motivation

A gene can produce multiple transcript isoforms through alternative splicing, alternative transcription initiation and alternative polyadenylation. These isoforms may respond differently to a biological perturbation. Conventional gene-level differential expression analysis can obscure such heterogeneity when expression is summarized across transcripts. Testing each transcript independently, on the other hand, increases the number of hypotheses and does not directly account for correlated measurements.

The methods in this study jointly analyze transcript expression from paired samples to identify two kinds of molecular signals:

1. **Differentially expressed genes:** changes in the overall expression of a gene, differences in the response among its isoforms, or both.
2. **Differentially enriched gene sets:** changes shared across a biological pathway, together with gene-specific and isoform-specific responses within that pathway.

The approach builds on the mixed-model score-testing framework previously introduced in [JAGUAR](https://github.com/cramanuj/JAGUAR), adapting the statistical idea to paired observations and heterogeneous transcript-level responses. Unlike JAGUAR, which addresses multi-tissue genetic associations, this work focuses on expression changes associated with a paired biological perturbation.

## Statistical framework

### 1. Isoform-aware differential expression

For one gene, the preprint models expression as:

```math
Y = T\alpha + R\beta + Au + Bv + \xi
```

| Term | Interpretation |
| --- | --- |
| $Y$ | Stacked expression measurements for the gene's isoforms across subjects and conditions |
| $T\alpha$ | Isoform-specific baseline expression |
| $R\beta$ | Average change in expression between the pre- and post-radiation conditions |
| $Au$ | Subject-specific random intercept accounting for the paired design |
| $Bv$ | Isoform-specific deviations in the response to radiation |
| $\xi$ | Residual variation |

The exposure indicator $R$ is binary (0 = pre-radiation; 1 = post-radiation). The random terms are modeled independently, with covariance contributions $\tau AA^T$, $\gamma BB^T$ and $\epsilon I$ for subject, isoform-specific response and residual variation, respectively.

The gene-level global null hypothesis is:

```math
H_0: \beta = 0,\quad \gamma = 0.
```

This asks whether there is evidence of either a shared treatment-associated shift in expression or a heterogeneous response across the isoforms of the gene. Under the null, the model contains expression baselines and the subject random intercept, but no radiation-associated terms.

### 2. Isoform-aware gene-set analysis

For a predefined collection of functionally related genes, the model is extended to:

```math
Y = T\alpha + G\lambda + R\beta + Au + Bv + Cw + \xi
```

The additional term $G\lambda$ represents gene-specific expression baselines, and $Cw$ describes gene-specific deviations in treatment response. The latter has a covariance contribution $\phi CC^T$.

The global null for the pathway is:

```math
H_0: \beta = 0,\quad \gamma = 0,\quad \phi = 0.
```

| Component | Scientific question |
| --- | --- |
| $\beta$ | Does the gene set exhibit a common expression response? |
| $\gamma$ | Does the response vary across transcript isoforms? |
| $\phi$ | Does the response vary across genes in the set? |

This is a phenotype-associated, joint gene-set test. It is not a single-sample pathway activity score and is not restricted to detecting changes in a common direction.

### 3. Joint score testing

The two methods combine scores for the fixed radiation effect and the relevant variance components, using variance-minimizing weights. In the notation of the manuscript:

```math
U_{\mathrm{DE}} = a_\beta U_\beta^2 + a_\gamma U_\gamma
```

```math
U_{\mathrm{GS}} = a_\beta U_\beta^2 + a_\gamma U_\gamma + a_\phi U_\phi
```

The nuisance parameters are obtained by fitting the reduced mixed-effects model under the null using maximum likelihood (with `lme4` in the original analysis). This avoids fitting the full alternative model for each hypothesis. The reference distribution of each combined quadratic score is approximated using Satterthwaite moment matching.

The manuscript uses the Benjamini–Hochberg procedure to account for testing multiple genes or gene sets. The joint p-value is evidence against the global null; it does not by itself identify a particular isoform, establish effect direction or quantify a clinically predictive biomarker. Follow-up analyses are needed to characterize individual expression changes.

See the [preprint](https://www.biorxiv.org/content/10.1101/086322v1.full.pdf) (Methods, equations 1–4) and the [supplementary document](./supplementary_material.pdf) for the score derivations.

## Simulation studies

The original study considered both common and heterogeneous treatment effects in simulated paired datasets. Gene-level comparisons included paired t-tests using aggregated transcript expression, transcript-by-transcript paired tests, and Fisher-combined transcript p-values. The pathway analysis was compared against GSVA, PLAGE, single-sample GSEA and combined z-score approaches using gene-level summaries.

The simulation experiments varied the number of transcripts, treatment signal, gene-specific and isoform-specific variation, and overlap among gene sets. Statistical power, empirical type I error and, where appropriate, area under the ROC curve were used to evaluate performance.

The supplementary material reports the following empirical null rejection rates at a nominal 5% level for the proposed methods:

| Simulation scenario | Empirical null rejection rate |
| --- | ---: |
| Differential expression: single-gene simulation | 4.81% |
| Differential expression: multiple-gene simulation | 5.78% |
| Gene-set analysis: single-set simulation | 4.36% |
| Gene-set analysis: overlapping gene sets | 5.30% |
| Gene-set analysis: non-overlapping gene sets | 4.50% |

These are historical simulation results, not a new validation of an executable implementation. The preprint reports advantages in detecting signals involving heterogeneous transcript-level changes; the extent of improvement depends on the underlying signal structure and data.

## Application to breast cancer

The methods were evaluated using paired tumor specimens from **26 early-stage breast cancer patients** enrolled in a preoperative radiotherapy study. Expression profiles were generated using the Affymetrix Human Transcriptome Array 2.0 platform. The data are publicly available from the NCBI Gene Expression Omnibus:

- **GEO accession:** [GSE65505](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65505)
- **Platform:** [GPL17586](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL17586)
- **Comparison:** Tumor samples obtained before and after radiotherapy, paired by patient.

The GEO series includes additional samples; the 26 paired patients represent the analysis cohort reported in this preprint. The study used robust multi-array average (RMA) normalization with Bioconductor microarray tools, assessed potential batch effects and used ComBat correction where indicated. Differential expression testing focused on genes with at least two measured transcript features.

### Differential expression results

The following numbers of genes were reported at 5% FDR in the preprint:

| Method | Genes identified |
| --- | ---: |
| Isoform-aware joint score test | **12,414** |
| Transcript-level paired t-tests, Fisher-combined p-values | 11,944 |
| Median transcript expression, paired t-test | 4,729 |
| Winsorized mean transcript expression, paired t-test | 3,353 |

Functional enrichment of the score-test results highlighted signaling networks including PI3K–AKT, JAK–STAT, cytokine signaling, metabolism and apoptosis. These findings identify candidate biological processes undergoing transcriptional changes; the analysis alone does not demonstrate a causal mechanism or clinical treatment benefit.

### Gene-set results

The investigators considered 24 oncogenic signaling pathways and 7 tumor microenvironment signatures. The isoform-aware score test detected all 31 selected gene sets at 5% FDR. For comparison, GSVA, PLAGE, ssGSEA and the combined z-score analysis detected 22, 26, 25 and 27 sets, respectively.

These are findings for the selected pathways in the original paired cohort, not a claim of universal superiority or confirmation of response-predictive biomarkers. Independent validation is needed for any clinical application.

## Repository contents

This is the manuscript and supplementary-methods archive.

| File(s) | Description |
| --- | --- |
| [`bioarchive_acharya_et_al.pdf`](./bioarchive_acharya_et_al.pdf) | Manuscript PDF preserved in this repository |
| [`bioarchive_acharya_et_al.tex`](./bioarchive_acharya_et_al.tex) | LaTeX manuscript source |
| [`supplementary_material.pdf`](./supplementary_material.pdf) | Mathematical derivations, null-simulation results and comparative methods |
| [`bioarchive_acharya_et_al.bib`](./bioarchive_acharya_et_al.bib) | Bibliographic references |
| [`Figure1a.pdf`](./Figure1a.pdf), [`Figure1b.pdf`](./Figure1b.pdf) | Differential expression simulation performance |
| [`Figure2a.pdf`](./Figure2a.pdf), [`Figure2b.pdf`](./Figure2b.pdf), [`Figure3.pdf`](./Figure3.pdf) | Gene-set simulation performance |
| [`Figure4.pdf`](./Figure4.pdf), [`Figure4a.pdf`](./Figure4a.pdf), [`Figure4b.pdf`](./Figure4b.pdf) | Figure files for radiation-associated pathway and signature analyses |
| `bmc_article.cls`, `bmc_article.bst` | LaTeX class and bibliography style |

The repository PDF is a manuscript version maintained during development; the [bioRxiv preprint](https://www.biorxiv.org/content/10.1101/086322v1.full.pdf) is the canonical public preprint.

## Reproducibility and future development

The original companion analysis-code repository is no longer available. The present repository preserves the scientific manuscript, supplementary derivations and figures, but **does not contain the historical R scripts or an installable R package**.

The relevant sources for reconstructing and validating the analytical workflow are:

1. The full preprint, including both model specifications and simulation designs.
2. The [repository copy of the supplementary methods](./supplementary_material.pdf), also linked from [bioRxiv](https://www.biorxiv.org/content/biorxiv/suppl/2016/11/08/086322.DC1/086322-1.pdf).
3. Chapter 4 and Appendix 3 of the 2016 Duke University dissertation, [*Efficient Analysis of Complex, Multi-modal Genomic Data*](https://dukespace.lib.duke.edu/server/api/core/bitstreams/b5527e11-2402-4ec2-9568-0eaeb303c585/content#page=124).
4. The raw and processed expression data and sample annotations in [GSE65505](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65505).

A future implementation would require correctly matched sample identifiers, subject and condition metadata, a transcript-to-gene map, and predefined gene-set membership. Any reconstructed implementation should be validated against the original derivations, null simulations, power simulations and reported cohort-level results before use. Software installation instructions will be provided if an executable package is released.

## Citation

If you refer to the methods or findings, please cite:

> Acharya CR, Owzar K, Horton JK, Allen AS. Exploiting expression patterns across multiple gene isoforms to identify radiation response biomarkers in early-stage breast cancer patients. *bioRxiv*. 2016. doi: [10.1101/086322](https://doi.org/10.1101/086322).

```bibtex
@article{Acharya2016Radiation,
  author  = {Acharya, Chaitanya R. and Owzar, Kouros and Horton, Janet K. and Allen, Andrew S.},
  title   = {Exploiting expression patterns across multiple gene isoforms to identify radiation response biomarkers in early-stage breast cancer patients},
  journal = {bioRxiv},
  year    = {2016},
  doi     = {10.1101/086322},
  url     = {https://doi.org/10.1101/086322}
}
```

This work is intended for research and methodological development. No software license is asserted by this README; consult the applicable rights and terms for the manuscript, figures and source materials.
