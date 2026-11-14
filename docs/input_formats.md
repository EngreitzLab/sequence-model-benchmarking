# Input formats

Paper reproduction reads versioned artifact directories at
`<data_dir>/<artifact_id>/<file>`. [The manifest](../resources/manifest.tsv)
lists every file, its size and SHA-256. TSV files have a header; `.tsv.gz`
files are gzip-compressed. Parquet files retain typed columns. JSON/YAML files
record settings and sequence geometry.

The [CRISPRi example](../resources/example/crispri/README.md) is runnable.
[Table previews](../resources/example/table_previews/README.md) show the first
five records of other inputs with all original columns; those previews are
for inspection and do not form complete analysis datasets. The schemas below
name the fields used at the main analysis entry points. Additional source
annotations can remain in each file.

## Shared conventions

- Genomic intervals are zero-based and half-open; chromosome and genome
  assembly are explicit. Construct-relative coordinates are labeled separately.
- Identifiers are strings. Keep case and punctuation, including versioned gene
  IDs; the documented gene joins strip versions where required.
- Missing predictions remain missing. A finite zero is a valid prediction.
  Eligibility uses status fields and the analysis configuration.
- Join on the documented identifiers. Duplicate keys, incomplete model members
  and absent matched backgrounds must not acquire extra weight through a join.

## CRISPRi observations and predictions

An observation is one tested element-gene pair in one cell type. The included
[benchmark file](../resources/example/crispri/crispri_k562_benchmark_v1/k562_crispri_benchmark.tsv.gz)
contains 423 records and 42 columns. The analysis uses:

| Fields | Type and meaning |
|---|---|
| `chrom`, `chromStart`, `chromEnd` | Chromosome string and integer element bounds in GRCh38 |
| `name` | Unique tested-link identifier |
| `measuredGeneSymbol`, `measuredGeneEnsemblId` | Target gene identifiers |
| `CellType`, `Dataset` | Experimental cell type and source dataset |
| `Significant`, `Regulated`, `ValidConnection` | Boolean flags; `Regulated = Significant AND EffectSize < 0`; `ValidConnection` excludes promoter/exon overlaps |
| `EffectSize`, `distanceToTSS` | Numeric experimental effect and element-to-TSS distance in bp |
| `direct_vs_indirect_negative` | Numeric case weight required for held-out comparisons; applied to positive and negative observations |

K562 joins use `chrom, chromStart, chromEnd, measuredGeneSymbol`. Held-out
joins add `ExperimentCellType`, derived from `CellType`. Cerberus joins use
version-stripped Ensembl IDs instead of gene symbols. Boolean parsing in these
CRISPRi tables accepts true/false strings and numeric 1/0.

| Prediction file | Fields used beyond the pair identifiers |
|---|---|
| [AlphaGenome gradient example](../resources/example/crispri/alphagenome_crispri_k562_scores_v1/rna_gradient_dual_window_1mb.tsv.gz) | `normalized_score` (float), `is_within_context` (boolean), `score_window` (`left`, `right`, `both` or `center`) |
| [AlphaGenome permutation example](../resources/example/crispri/alphagenome_crispri_k562_scores_v1/permutation_midpoint_10perm.tsv.gz) | `mean_lfc`, `score_oriented` (floats); `n_permutations`, `track_index`, `permute_width`, `seed` (integers); `center_strategy`, `shuffle_mode`, `failure_reason` (strings); `is_within_context` |
| [Cerberus gradient](../resources/example/crispri/cerberus_crispri_scores_v1/rna_gradient.tsv.gz) and [permutation](../resources/example/crispri/cerberus_crispri_scores_v1/permutation.tsv.gz) | `cohort`, `cell`, `gene_id`, `chrom`, `start`, `end`, `name`; `normalized_score` for gradients or `mean_lfc` for permutation; `n_checkpoints`, `is_within_context`, `failure_reason`; permutation also has `n_permutations` |
| [Comparator matrix](../resources/example/crispri/crispri_comparator_scores_v1/k562_comparators.tsv.gz) | Pair identifiers, `Regulated`, `ValidConnection`, plus `score_oriented__<predictor>` (float) and `eligible__<predictor>` (boolean), as selected in the benchmark config |
| [ABC candidate elements](../resources/example/crispri/crispri_comparator_scores_v1/k562_abc_dnase_candidates.tsv.gz) | `#chr`, `start`, `end`, `TargetGeneEnsemblID`, `CellType`, `ABC.Score.Feature`; overlapping candidates are summed per tested element and gene |

Higher oriented scores imply stronger regulation. Permutation scores use
`score_oriented = -mean_lfc`. Eligible permutation records have ten shuffles
and `failure_reason = scored`; Cerberus additionally requires eight checkpoints.
Held-out AlphaGenome permutation files retain `track_indices` and
`track_mean_lfcs` as aligned comma-separated lists. The selected unstranded
track is extracted according to the cell type. See the
[CRISPRi guide](benchmarks/crispri.md) and
[benchmark configuration](../config/benchmarks/crispri.yaml) for complete settings.

## Sequence-edit predictions

`sequence_edits_predictions_v1/member_sums.tsv.gz` has one row per
study/model/construct/readout/checkpoint/orientation. The
[member preview](../resources/example/table_previews/sequence_edit_members.tsv)
retains all 19 columns.

| Fields | Type and meaning |
|---|---|
| `study`, `model`, `genome`, `allele_id`, `edit_id`, `readout` | Group identifiers; `allele_id` identifies a construct and `edit_id` groups constructs for one edit; `readout` is `rna` or `cage` |
| `checkpoint`, `orientation`, `shift` | Prediction-member identifiers and shift in bp; members must be unique within the group |
| `reference_sum`, `alternate_sum` | Finite numeric signals after model transforms, strand restoration and reference-coordinate mask integration |
| `reference_mask_bp` | Integer reference mask length: 2,671 for RNA, 768 for CAGE |
| `eligible`, `observed_construct`, `tss_deleted` | Booleans serialized as `True` or `False` |
| `reference_sequence_id`, `alternate_sequence_id` | Sequence provenance identifiers |
| `dataset`, `reference_tss` | Source dataset and reference TSS metadata |

The selected benchmark uses hg38 and zero shift. Member counts are specified
by [model configuration](../config/benchmarks/sequence_edits.yaml).
Reference and alternate signals are averaged separately before percent effects
are calculated. SWAP-seq then aggregates effects using the experimental
barcode/design/replicate hierarchy.

The [SWAP-seq measurement preview](../resources/example/table_previews/swap_barcode_measurements.tsv)
retains source column names, including `Deletion Pair Name (per barcode)`,
`Swap-seq edit name (per edit)`, `Swap-seq edit index (per edit)`, `BioRep`,
`FFRep`, and
`Swap-seq final effect size percent`. These provide construct identity,
edit membership, replicate identity and observed percent effect. Do not
replace the design weights with an unweighted construct mean. See
[sequence-edit methods](benchmarks/sequence_edits.md#swap-seq-experimental-aggregation).

## MPRA observations and predictions

The [reporter-pair preview](../resources/example/table_previews/mpra_reporter_pairs.tsv)
shows `mpra_reporter_observations_v1/pairs.tsv.gz`. Both `pair_uid` and the
combination `library, enhancer_id, promoter_id` are unique.

| Fields | Type and meaning |
|---|---|
| `pair_uid`, `library`, `enhancer_id`, `promoter_id` | String identifiers for the assayed pair and its library |
| `BC_count` | Barcode count; pairs below ten are excluded from parameter fitting |
| `median_log2p1_bc_score` | Numeric observed expression used for alignment and fitting |
| `presp`, `basal` | Supplied experimental promoter responsiveness and basal strength; missing values exclude parameter fits |
| `gene_name`, `enhancer_altname`, `median_bc_score`, `expression_source_line_number`, `responsiveness_source_line_number` | Source annotations and traceability |

`mpra_reporter_alphagenome_v1/rna_track571_scores.parquet` contains
`pair_uid, construct_condition, head, track_index, region_name, score_sum,
construct_within_model_window, model_sequence_length`. The configured selection
requires one score per observed pair, a finite nonnegative `score_sum`, complete
construct coverage and a 16,384 bp input. The selected head is `rna_seq`,
track 571, `construct_condition = full_construct` and
`region_name = reporter_exon_union_with_barcode`, as specified in
[the MPRA configuration](../config/benchmarks/mpra.yaml).

In-genome prediction files use matched backgrounds:

| File and preview | Joining fields and values |
|---|---|
| [pair_inventory.tsv.gz](../resources/example/table_previews/mpra_host_pairs.tsv) | `pair_uid`, `host_id`, donor/host annotations and exclusions, including `construction_exclusion` and `primary_exclusion` |
| [pair_replicates.tsv.gz](../resources/example/table_previews/mpra_host_replicates.tsv) | `pair_uid`, `host_id`, `replicate`, `focal_sequence_id`, `background_sequence_id` |
| [sequence_scores.tsv.gz](../resources/example/table_previews/mpra_sequence_scores.tsv) | `sequence_id`, `head`, `track_index`, `region_name`, `region_bp`, `score_sum`, with sequence and replicate metadata |

Join focal and background IDs to `sequence_id` before forming effects.
Reporter basals are comparison values; in-genome basals come from each
matched background. [MPRA methods](benchmarks/mpra.md) define all filters,
log transforms and fits.

## Ablations

The [ablation guide](benchmarks/ablations.md#score-file-columns) defines the
score columns, including `pair_id`, `mean_lfc`, `perm_mean_lfcs`, reference RNA
and mask geometry. The [score preview](../resources/example/table_previews/ablation_scores.tsv)
shows original regional-ablation records. Artifacts contain `scores.tsv.gz` and `labels.tsv.gz`, with
condition maps or geometry tables according to the experiment. Retain the
background condition and reference-shuffle replicate as well as focal
permutation counts. Those are distinct dimensions of the experiment.

## CTCF readouts and simulation

| File and preview | Fields and units |
|---|---|
| [sequences.tsv](../resources/example/table_previews/ctcf_sequences.tsv) | `sequence_id` identifies a construct; `locus_id`, `condition`, `architecture`, `background`, `release_background` distinguish experimental settings; genome coordinates and `sequence_sha256` identify its sequence |
| [rna_scores.tsv](../resources/example/table_previews/ctcf_rna_scores.tsv) | `sequence_id`, `head`, `track_index`, `region_name`, `region_intervals_0based`, `region_bp`, `score_sum`; sums are linear RNA signal before baseline normalization |
| [contact_pixels.tsv](../resources/example/table_previews/ctcf_contact_pixels.tsv) | `sequence_id` (string), `row_bin`, `col_bin` (integers), `value` (float in model log-enrichment units); bins are 2,048 bp |
| [human_replicate_readouts.tsv](../resources/example/table_previews/ctcf_simulation_readouts.tsv) | `geometry_id`, `baseline_geometry_id`, `locus_id`, `architecture`, `replicate`, `seed`; integer `n_measured_steps`, `n_ordinary_bridged_steps`, `n_rosette_bridged_steps` retain simulation counts |

RNA tracks follow the target gene strand. Contact pixels and exon values
require their accompanying region/mask tables; final fold changes alone do
not reproduce those reductions. Simulation counts are pooled across five
trajectories before normalization to the corresponding baseline.
[CTCF methods](benchmarks/ctcf.md) distinguish RNA ratios, contact-enrichment
changes and simulated bridged time.
