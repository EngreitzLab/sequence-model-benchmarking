# Input formats

Paper reproduction reads versioned artifact directories at
`<data_dir>/<artifact_id>/<file>`. [The manifest](../resources/manifest.tsv)
lists every file, its size and SHA-256. TSV files have a header; `.tsv.gz`
files are gzip-compressed. Parquet files retain typed columns. JSON/YAML files
record settings and sequence geometry. [Reproduction](reproduction.md) describes
importing the published data package and the inputs excluded from that deposit.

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
- Source missingness and eligibility remain explicit. A finite zero is a valid
  prediction. Full-cohort CRISPRi evaluation assigns zero to ineligible scores
  while retaining separate eligibility and imputation flags.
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
| [Comparator matrix](../resources/example/crispri/crispri_comparator_scores_v1/k562_comparators.tsv.gz) | Pair identifiers, `Regulated`, `ValidConnection`, plus `score_oriented__<predictor>` (float) and `eligible__<predictor>` (boolean), as selected in the benchmark config. ENCODE-rE2G uses unweighted means over matched elements. ABC uses sums. |
| [ABC candidate elements](../resources/example/crispri/crispri_comparator_scores_v1/k562_abc_dnase_candidates.tsv.gz) | `#chr`, `start`, `end`, `TargetGeneEnsemblID`, `CellType`, `ABC.Score.Feature`; overlapping candidates are summed per tested element and gene |

Higher oriented scores imply stronger regulation. Permutation scores use
`score_oriented = -mean_lfc`. Eligible permutation records have ten shuffles
and `failure_reason = scored`; Cerberus additionally requires eight checkpoints.
Held-out AlphaGenome permutation files retain `track_indices` and
`track_mean_lfcs` as aligned comma-separated lists. The selected unstranded
track is extracted according to the cell type. See the
[CRISPRi guide](benchmarks/crispri.md) and
[benchmark configuration](../config/benchmarks/crispri.yaml) for complete settings.

`alphagenome2_crispri_scores_v1` contains `k562_rna_gradient.tsv.gz`,
`k562_permutation.tsv.gz`, `heldout_rna_gradient.tsv.gz` and
`heldout_permutation.tsv.gz`. These preserve saved AG2 scores and scorer status;
the importer concatenates the four held-out cell types. K562 AG2 joins use
`chr, start, end` and version-stripped `TargetGeneEnsemblID`. Held-out joins
use element coordinates, `CellType` and `measuredGeneSymbol`.
Gradient inputs provide `normalized_score`; permutation inputs provide
`mean_lfc, n_permutations, is_within_context, failure_reason`.

The main cohorts contain all 10,356 valid K562 links (471 positives) for eleven
predictors and all 2,460 held-out links (72 positives) for nine predictors.
Generated observations retain `score__<predictor>`, `status__<predictor>`,
`eligible__<predictor>` and `imputed__<predictor>`. Keep a genuine computed zero
distinct from an imputed zero. Feature analyses and S5 agreement use their own
cohorts, defined in the benchmark configuration.

## User cohort pairs

`prepare_crispri_pairs.py --generic` converts a user table for the
[new-data scoring route](scoring_new_data.md). One row is one element-gene
pair in one cell type. Two formats are accepted:

| Format | Required fields | Gene identifier |
|---|---|---|
| EPCrisprBenchmark | `chrom` (string), `chromStart`, `chromEnd` (integers, GRCh38), `name` (element identifier) | `measuredGeneEnsemblId`, or else `measuredGeneSymbol` resolved to a unique GENCODE v46 gene |
| Scorer | `element_chr`, `element_start`, `element_end`, `element_id` | `gene_id` (Ensembl) |

A table with all scorer fields is used as given; partial scorer fields are
an error. Labels (`Regulated`, `Significant`, `EffectSize`, ...) are optional,
so genome-wide candidate pairs are valid. Every input column and the row
order are kept. The output adds or normalizes the scorer fields; `gene_id`
is version-stripped. Preparation stops on missing values, non-integer
coordinates, `end < start`, duplicate `element_chr, element_start,
element_end, gene_id` keys, unresolved or ambiguous symbols, a `CellType`
column that differs from the cohort label, or a table in which no gene is
in GENCODE v46. Zero-length elements are kept. Preparation counts genes absent from GENCODE v46. AG1 omits those pairs
from its score output. Cerberus and AG2 retain them with a failure status.

## User sequence edits

`prepare_edits.py` checks a user edit table for the
[new-edit scoring route](scoring_new_edits.md). One row is one edit of the
hg38 reference, read as text (empty cells stay empty strings).

| Field | Required | Meaning |
|---|---|---|
| `edit_id` | Yes | Unique, non-empty, no tabs or newlines |
| `chrom`, `start`, `end` | Yes | hg38 reference interval, 0-based half-open; `start == end` inserts before `start` |
| `ref` | Yes | The reference bases of the interval, uppercase; must equal the FASTA; empty for an insertion |
| `alt` | Yes | The replacement, uppercase `A`, `C`, `G`, `T` or `N`; empty for a deletion; any length, so indels and cassette swaps are one row |
| `measuredGeneEnsemblId` or `measuredGeneSymbol` | One of them | Target gene. Ensembl IDs are version-stripped; symbols must name exactly one GENCODE v46 gene, as for [user cohort pairs](#user-cohort-pairs) |
| `edit_site` | No | 0-based coordinate on which `anchor: edit` centres the inputs; default `start` |

Other columns pass through to every output. Preparation stops on a missing
field, a duplicate `edit_id`, non-integer coordinates, an interval outside the
chromosome, a `ref` that differs from the FASTA, an empty `ref` and `alt`,
lower-case or non-nucleotide bases, unresolved or ambiguous symbols, or a
table in which no gene is in GENCODE v46. A gene absent from GENCODE v46 keeps
its row with `failure_reason = missing_annotation`. Columns named like the
added fields (`gene_id`, `gene_symbol`, `gene_chrom`, `gene_strand`,
`gene_start`, `gene_end`, `gene_tss`, `exon_bp`, `anchor_position`,
`failure_reason`) are errors.

Length changes follow the manuscript: the input keeps its left boundary and
native sequence is extended or trimmed at the right. An edit whose
replacement and native flank do not fit the input is out of wrapper: it is
ineligible and keeps reference-only diagnostics. Every assembly first
rebuilds the reference from an identity edit and stops if it differs.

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

`ag2_prime_editing_v1/{ve,swap}_member_sums.parquet` uses the same member schema,
with `model = ag2` and two orientations per readout. `checkpoint = 0` is a
positional member identifier, not a released checkpoint or immutable weights
hash. Companion request, completion, track and provenance records identify the
hosted `ALL_FOLDS` study snapshot. The selected nine readouts share 324 edits.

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

The deposited AG1 table selects these 17,067 full-construct exon sums; it does
not contain all original control conditions and regions. Its historical staging
record predates that selection; the current artifact manifest identifies the
selected file checksum.

`mpra_reporter_alphagenome2_v1/reporter_exon_sums.parquet` contains the same
17,067 pair IDs and selected reporter region. Additional fields include
`model, model_version, column, ag2_track_name, imputation_mode, sequence_sha256`.
AG2 `track_index = 571` is the retained AG1-equivalent field. For this request,
`selected_tracks.tsv` maps request-local `rna_seq__0` to API response column 8
and the observed unstranded K562 polyA+ paired-end RNA track. These local
columns are not universal AG2 track indices.

[The AG2 MPRA configuration](../config/benchmarks/mpra_ag2.yaml) validates this
mapping and `model_sequence_length_bp = 16384`; this is the model window, not
the variable reporter-construct length. Calibration uses 10,405 eligible pairs,
expression uses all 17,067 pairs and each reconstruction uses 5,592 pairs.
The calibration and parameter fits are in sample. Both MPRA configurations use
`model_sequence_length_bp`; AG2 configuration contains reporter definitions only.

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

RNA tracks follow the target gene strand. Contact pixels and RNA sums
require their accompanying region/mask tables. One-base exon-value NPZ files
are optional cross-checks and are excluded from the deposit; ordinary RNA
readouts use the released scorer sums. Final fold changes alone do not
reproduce these reductions. Simulation counts are pooled across five
trajectories before normalization to the corresponding baseline.
Human AG1 contact uses float64
`mean(exp(condition pixels))/mean(exp(baseline pixels))` within locus and
background; Figure 2n summarizes those ratios across
loci. Car2 retains geometric ratios. Log changes and geometric ratios remain
human diagnostic fields.

`ctcf_alphagenome2_v1` contains:

| File | Contract |
|---|---|
| `car2_rna_exon_sums.parquet` | Eight observed ES-Bruce4 RNA sums, Car2 exon union, AG1-equivalent track 26 |
| `human_rna_exon_sums.parquet` | Eighty native human RNA sums, `promoter_exon_union`, strand-matched K562 tracks 119/390 |
| `contact_pixels.parquet` | 334 selected pixels; `run, condition, sequence_id, row_bin, column_bin, bin_width_bp, value, scale`; `scale = linear_OE`, bin width 2,048 bp |
| `{car2,ten_loci}_{sequence,region}_manifest.parquet` | Sequence hashes and edited-coordinate regions used to verify RNA identities and complete enhancer-by-promoter pixel selections |
| `{car2,ten_loci}_{build,complete,run}.json` and `{car2,ten_loci}_selected_tracks.tsv` | Preparation, model and track provenance |

AG2 pixels are already linear observed/expected values. Human contact uses
arithmetic means directly; Car2 uses geometric means through `log(pixel)`.
Car2 contact is imputed ES-E14, distinct from AG1 mESC. HCT116 and K562 human
contact response-local keys are `contact_maps__0` and `contact_maps__5`; Car2
ES-E14 uses `contact_maps__2`. The CTCF configuration controls model/version,
RNA tracks, baselines and contact bins/conditions; `ctcf_ag2_readouts` records
that configuration in provenance. See [CTCF methods](benchmarks/ctcf.md) for
track differences and simulation limits.
