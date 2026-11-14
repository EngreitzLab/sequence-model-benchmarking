# MPRA analysis scripts

Definitions, inputs and provenance are in `docs/benchmarks/mpra.md`.
Run from the repository root with the analysis Python; `R=results/release`.

| Script | Step | Command |
|---|---|---|
| `estimators.py` | Alignment, basal, activity, responsiveness, residuals, formulas, box statistics | imported |
| `reporter_parameters.py` | Pair filters, pooled alignment, reporter parameters (2f/g, S3b reporter) | `python workflow/scripts/mpra/reporter_parameters.py --pairs $R/mpra_reporter_observations_v1/pairs.tsv.gz --scores $R/mpra_reporter_alphagenome_v1/rna_track571_scores.parquet --outdir results/mpra/reporter_parameters` |
| `reporter_models.py` | 2h residuals, S3c, reconstructions (2e/i, S3d-i) | `python workflow/scripts/mpra/reporter_models.py --parameters-dir results/mpra/reporter_parameters --outdir results/mpra` |
| `ingenome_parameters.py` | Matched-background parameters (S3b in-genome, S3j-o) | `python workflow/scripts/mpra/ingenome_parameters.py --ingenome-dir $R/mpra_ingenome_alphagenome_v1 --reporter-observations results/mpra/reporter_parameters/observations.tsv --outdir results/mpra/ingenome_parameters` |
| `promoter_classes.py` | Gene class (S3p) and motif class (S3q) | `python workflow/scripts/mpra/promoter_classes.py --reporter-observations results/mpra/reporter_parameters/observations.tsv --ingenome-promoters results/mpra/ingenome_parameters/promoter_parameters.tsv --annotations-dir $R/mpra_promoter_annotations_v1 --outdir results/mpra/promoter_classes` |
| `constructs.py` | Rebuild reporter constructs; `--check` compares hashes with the scorer | `python workflow/scripts/mpra/constructs.py --constructs-dir $R/mpra_reporter_constructs_v1 --pairs $R/mpra_reporter_observations_v1/pairs.tsv.gz --check` |

All scripts accept `--benchmark-config` (default `config/benchmarks/mpra.yaml`)
and assert the expected cohort sizes recorded there. Residualized and
original responsiveness are kept in separate columns and files, and the
three reconstructions are labeled by `model`.

`prepare_sequences.py` rebuilds reporter or endogenous DNA from the released
design; `collect_predictions.py` collects newly scored endogenous shards into
the downstream schema. Preparation targets and the optional GPU route are described in
[MPRA inference](../../../docs/benchmarks/mpra.md#optional-inference).
`inference_mpra_reporter` and `inference_mpra_endogenous` remain outside the
paper targets. The endogenous builder rescores the 401 historical reuse cases.
