# Scoring new enhancer-gene data

This guide is for scoring a new CRISPRi-style enhancer-gene table with the
manuscript's scoring methods. The manuscript settings in
`config/scoring/runs.yaml` are a fixed preset. A user cohort runs the same
scorers with its own pairs, its own AlphaGenome ontology, its own Cerberus
RNA biosample and, for AlphaGenome 2, its own reference condition or
conditioning cells. Outputs are pair-level score tables. The [worked CRISPR_comparison example](#benchmark-scores-against-crispri) connects AG1 gradients to experimental labels.
Sequence edits use the same cohort file under `edit_cohorts`
([scoring new sequence edits](scoring_new_edits.md)).

| Model | Methods | Status |
|---|---|---|
| AlphaGenome (AG1) | `ag1_permutation`, `ag1_gradient` | Available |
| Cerberus | `cerberus_permutation`, `cerberus_gradient` | Available ([Cerberus](#cerberus)) |
| AlphaGenome 2 (hosted API) | `ag2_permutation`, `ag2_gradient` | Available ([AlphaGenome 2](#alphagenome-2)); needs your own API key |

## Quick start

Copy the K562 [cohort example](#cohort-file) into the two named configuration files and unpack the published reference annotation and track metadata. Run the first command on CPU. Inspect the track selection before starting inference with the required model weights or API credentials.

```bash
snakemake -s workflow/Snakefile -c1 scoring_prepare_cohorts
snakemake -s workflow/Snakefile -n inference_cohorts
snakemake -s workflow/Snakefile -c1 inference_cohorts
```

Scores are under `results/predictions/scoring/cohorts/<name>/`. The [worked benchmark](#benchmark-scores-against-crispri) can run with the included K562 scores.

## Inputs

| Input | Configuration key | Notes |
|---|---|---|
| Pairs table | `cohorts.<name>.pairs` | Schema in [input formats](input_formats.md#user-cohort-pairs) |
| Cohort file | `scoring.cohorts` in `config/local.yaml` | Template [cohorts.example.yaml](../config/scoring/cohorts.example.yaml) |
| hg38 FASTA with `.fai` | `reference.hg38_fasta` | Same as the manuscript routes |
| GENCODE v46 parquet | `reference.gencode_v46_annotation` | Gene records, exon unions and symbol resolution |
| AG1 track metadata | `reference.alphagenome_track_metadata_human` | Lists each ontology's `rna_seq` tracks |
| AG1 weights | `checkpoints.alphagenome_all_folds` | Checked against the manuscript checksum |
| Inference Python | `software.inference_python` | Environment with `alphagenome-pytorch` and a GPU |
| Cerberus track table | Shipped: `resources/reference/scoring/cerberus_rna_tracks.tsv` | ENCODE RNA-seq tracks of the Cerberus human head |
| Cerberus weights | `checkpoints.cerberus_dir` | Eight checkpoints `f0c0`-`f7c0`, checked against the download manifest |
| Baskerville source | `software.baskerville_src` | Hashed into every Cerberus run configuration |
| Cerberus command | `software.cerberus_command` | Optional; the validated runtime is an Apptainer image ([cerberus.md](../workflow/envs/cerberus.md)) |
| AG2 interpreter | `software.alphagenome2_python` | Environment [alphagenome2.yaml](../workflow/envs/alphagenome2.yaml) with the `alphagenome` 2.0.0 client |
| AG2 API keys | `alphagenome2.api_key_files` or `SMB_ALPHAGENOME2_API_KEYS` | Your own keys; see [API keys](#api-keys) |
| AG2 conditioning cells | `cohorts.<name>.ag2.conditioning` | AnnData of raw counts, for the `cond_*` arms |

The unpacked [data deposit](https://doi.org/10.5281/zenodo.24738764) supplies
`inference_setup/reference/gencode.v46.annotation.parquet` and
`inference_setup/reference/track_metadata_human.parquet`. Set the corresponding
reference paths to those files. Table S2 rows D01 and D07 identify the
human genome and AG1 checkpoint.

[Scoring](scoring.md) and [config/scoring/local.example.yaml](../config/scoring/local.example.yaml)
describe the reference and checkpoint settings.

## Cohort file

Each cohort declares a name, a pairs table, a cell-type label, the methods
and one section per model. Names become output directories. The label is
written to the `CellType` column of every score; a `CellType` column already
in the table must equal it. Unknown keys, duplicate keys, a model section
without its methods and methods without their section are errors.

```yaml
version: 1
cohorts:
  my_k562_screen:
    pairs: resources/example/crispri/crispri_k562_benchmark_v1/k562_crispri_benchmark.tsv.gz
    cell_type: K562
    methods: [ag1_permutation, ag1_gradient]
    ag1:
      ontology_curie: 'EFO:0002067'
```

Name the file in `config/local.yaml` (`config/scoring/cohorts.yaml` is
ignored by Git):

```yaml
scoring:
  cohorts: config/scoring/cohorts.yaml
reference:
  gencode_v46_annotation: results/downloads/AG_benchmarking_data_v1/inference_setup/reference/gencode.v46.annotation.parquet
  alphagenome_track_metadata_human: results/downloads/AG_benchmarking_data_v1/inference_setup/reference/track_metadata_human.parquet
```

With the archive unpacked as in the [reproduction guide](reproduction.md), `snakemake -s workflow/Snakefile -c1
scoring_prepare_cohorts` prepares all 423 example pairs on CPU and selects
K562 permutation track 571. Replace `pairs` with your own table and set the
cell type and ontology for that screen. The [cohort template](../config/scoring/cohorts.example.yaml)
includes Cerberus and AG2 settings.

An invalid cohort file stops every Snakemake target, including the paper
targets. Remove `scoring.cohorts` to return to manuscript-only configuration.

## Ontology

`ag1.ontology_curie` is required and is your decision. Use the AG1 ontology
term of the biosample in which the experiment was performed. The track
metadata `ontology_curie` and `biosample_name` columns list the available
terms. The code never chooses, ranks or suggests an ontology. When the
experimental biosample has no AG1 RNA-seq tracks, any substitute is a
scientific choice that you make and report.

The manuscript terms were K562 `EFO:0002067`, GM12878 `EFO:0002784`,
HCT116 `EFO:0002824`, Jurkat `CLO:0007045` and WTC11 `EFO:0009747`.

## Tracks

Tracks come only from the declared ontology's AG1 `rna_seq` tracks.

| Method | Rule | Override |
|---|---|---|
| Permutation | The single unstranded track for every gene; without one, all stranded tracks, each gene using its strand-matched subset | `ag1.permutation_tracks` (indices of that ontology; one index is used for every gene, several give the strand-matched subset) |
| Gradient | Unstranded plus gene-strand tracks, as in the manuscript | None |

The rule reproduces the manuscript's selected unstranded tracks (K562 571,
GM12878 573, HCT116 577, Jurkat 566, WTC11 586). Several unstranded tracks,
or stranded tracks on one strand only, stop permutation with the candidate
list; set `permutation_tracks` explicitly. Review the selection before
scoring:

```bash
python workflow/scripts/scoring/select_tracks.py --model ag1 \
    --metadata /path/to/track_metadata_human.parquet \
    --ontology-curie EFO:0002067 --output tracks_EFO_0002067.tsv
```

The TSV has one row per track with `strand`, `assay_title` and booleans
`permutation_{plus,minus}_strand_genes` and `gradient_{plus,minus}_strand_genes`.
The cohort route writes the same table to `alphagenome/tracks.tsv`.

## Commands

```bash
# CPU: validate and convert pairs, write the track tables, prepare Cerberus.
snakemake -s workflow/Snakefile -c1 scoring_prepare_cohorts
# Inspect the GPU and API jobs, then run them in a suitable allocation or profile.
snakemake -s workflow/Snakefile -n inference_cohorts
snakemake -s workflow/Snakefile -c1 inference_cohorts
# One cohort and method.
snakemake -s workflow/Snakefile -c1 \
    results/predictions/scoring/cohorts/my_k562_screen/alphagenome/gradient/scores.tsv
```

GPU rules request 64 GB host memory and four hours, as for the manuscript.
Cerberus production needs a completed pilot of the same cohort.
Large cohorts need a longer runtime through a profile or `--set-resources`.
Full 1 Mb gradients require the historically validated H200 class.

## Pinned settings

| Method | Settings |
|---|---|
| Permutation | Midpoint center, adaptive 131,072/262,144/524,288/1,048,576 bp context, ten 2 kb dinucleotide shuffles, seed 42, batch 2 |
| Gradient | Dual 1 Mb gene-edge windows, 5 kb padding, gradient checkpointing; ineligible pairs NaN by default |

These are the commands of the manuscript `primary_K562` routes with the
cohort's pairs, label, ontology and tracks. The gradient NaN default follows
the GM12878, Jurkat and WTC11 held-out routes and keeps an unscored pair
distinct from a computed zero. `gradient_nan_out_of_context: false` writes 0
as in the K562 and HCT116 routes. The permutation seed stream follows input
row order, so reordering a table changes its shuffles.

## Outputs

Under `results/predictions/scoring/cohorts/<name>/`:

| File | Contents |
|---|---|
| `inputs/pairs.tsv`, `inputs/provenance.json` | Scorer input with every input column; format, gene source and counts |
| `alphagenome/tracks.tsv`, `alphagenome/permutation_tracks.txt` | Track table and permutation indices |
| `alphagenome/permutation/scores.tsv` | `mean_lfc`, `score_oriented = -mean_lfc`, `track_indices`, `track_mean_lfcs`, `n_permutations`, `is_within_context`, `failure_reason` |
| `alphagenome/gradient/scores.tsv` | `normalized_score`, `raw_score`, `score_window`, `is_within_context`, `failure_reason` |
| `cerberus/tracks.tsv`, `cerberus/cell.json` | Biosample tracks with their categories; categories for preparation |
| `cerberus/prepared/` | `run_config.json`, `selected_tracks.tsv`, pair manifests, pilot pairs, frozen shuffles, `geometry_counts.tsv` |
| `cerberus/inference/production/<name>/{permutation,gradient}/scores.tsv` | Cerberus scores; schema in [Cerberus](#cerberus) |
| `alphagenome2/tracks.tsv`, `alphagenome2/conditioning/` | AG2 request identities; prepared conditioning cells |
| `alphagenome2/{permutation,gradient}/<arm>/scores.tsv` | AG2 scores; schema in [AlphaGenome 2](#alphagenome-2) |
| `alphagenome2/permutation/{plan,calls}/`, `alphagenome2/gradient/calls/` | AG2 call plan and raw-call stores |

AG1 score rows are keyed by `chr, start, end, TargetGeneEnsemblID` and carry
the remaining input columns. Input columns named like score columns are not
repeated. Pairs whose gene is absent from GENCODE v46 have no score row; the
preparation report counts them and the scorer `provenance.json` lists them.
For a Figure 1-style comparison, start with all valid tested links. Left-join
each predictor by cell type, coordinates and version-stripped gene ID. Use
`score_oriented` for permutation and `normalized_score` for gradient, and
apply the method's eligibility and completion checks. Assign zero to a
missing or ineligible score and keep an imputation flag. Starting with scored
rows alone changes the denominator and can change AUPRC. For the paper's
held-out estimand, supply the experimental case weights for both classes.
See the [cohort and estimator definitions](benchmarks/crispri.md#cohorts-and-estimators).

## Benchmark scores against CRISPRi

This example reads the included AG1 gradients for 423 K562 links. The experimental input keeps all 423 links. From the root of this repository, export the eligible predictions in the column format used by CRISPR_comparison. To use your AG1 gradients, set `source` to your cohort's `alphagenome/gradient/scores.tsv` and update the experimental table in the comparison configuration.

```bash
python - <<'PYTHON'
from pathlib import Path
import pandas as pd

source = "resources/example/crispri/alphagenome_crispri_k562_scores_v1/rna_gradient_dual_window_1mb.tsv.gz"
scores = pd.read_csv(source, sep="\t")
eligible = scores["is_within_context"] & scores["normalized_score"].notna()
if "failure_reason" in scores:
    eligible &= scores["failure_reason"].eq("scored")
scores["TargetGene"] = scores["measuredGeneSymbol"]
fields = ["chr", "start", "end", "name", "TargetGene", "CellType", "normalized_score"]
out = Path("results/example/ag1_gradient_predictions.tsv")
out.parent.mkdir(parents=True, exist_ok=True)
scores.loc[eligible, fields].to_csv(out, sep="\t", index=False)
PYTHON
```

`TargetGene` must use the symbol in the experimental table. Twelve eligible example rows have a different GENCODE symbol for the same Ensembl gene. For input without `measuredGeneSymbol`, join the experimental symbol by the version-stripped Ensembl ID before exporting. Coordinates are GRCh38, zero-based and half-open. `CellType` must match the experimental table. The [predictor configuration](../resources/example/crispri/ag1_gradient_pred_config.tsv) names the score column, treats larger values as stronger predictions and assigns zero to unmatched experimental links. CRISPR_comparison matches by cell type, gene symbol and overlapping interval. This example uses the maximum when several intervals match and keeps predictions overlapping a TSS. Figure 1 uses exact link IDs and its own eligibility rules. Its held-out analysis additionally requires direct-effect weights for both classes.

Place the [CRISPR_comparison repository](https://github.com/EngreitzLab/CRISPR_comparison/tree/50587422e6b11259ead6fbc6f867681c788f39b7) beside this repository. With its dependencies installed, run the named target inside CRISPR_comparison:

```bash
snakemake -s workflow/Snakefile --cores 1 --use-conda \
  results/ag1_example/ag1_example_crispr_comparison.html \
  --configfile ../sequence-model-benchmarking/resources/example/crispri/crispr_comparison.yaml
```

On the included example, the downstream report gives a K562 AG1 gradient AUPRC of 0.875476 in `performance_summary.txt`. The inputs contain 423 tested links and 417 eligible gradient predictions.

## Validation

GPU comparisons covered the AG1 and Cerberus manuscript routes. CPU tests cover preparation of user-defined cohorts. AG2 also has live API comparisons on selected cohorts. [Validation results](inference_validation.md)

| Checked | Not checked |
|---|---|
| Strict cohort and pairs validation on CPU fixtures | GPU execution of the cohort routes |
| Rendered cohort commands equal the manuscript `primary_K562` commands up to paths, label, ontology and tracks | Full-cohort GPU parity for a user-supplied dataset |
| Manuscript commands unchanged with and without cohorts (`tests/scoring/test_manuscript_invariance.py`) | Predictive performance on new cell types or assays |
| Generic preparation reproduces the manuscript K562 and held-out inputs | Symbols other than exact GENCODE v46 gene names |
| The track rule selects the manuscript tracks for the five manuscript ontologies | Ontologies outside the manuscript |
| The Cerberus category rule gives the manuscript categories and groups for the five manuscript descriptions; the shipped table reproduces the manuscript candidate rows | GPU execution of the Cerberus cohort routes and the cohort pilot checks |
| Cerberus cohort preparation runs on CPU fixtures; rendered cohort commands equal the manuscript Cerberus commands up to paths | Cerberus biosamples outside the manuscript |
| AG2 requests, reductions, keys, concurrency, retries and resume with a fake client; plans and reducer against the research and deposited AG2 runs; live calls on subsets, bit-identical to the research code on the same day ([AlphaGenome 2](#validation-and-limits)) | Live reproduction of the deposited AG2 permutation scores, which the hosted model no longer gives |

Gene symbols resolve only by exact, unique GENCODE v46 names. Older symbols
and names shared by several genes stop preparation with a list; supply
`measuredGeneEnsemblId` for those tables.

## Cerberus

`cerberus` names the Cerberus RNA biosample, which is your decision, and
optionally overrides the categories. Track types are `gene_strand`,
`unstranded` and `strand_sum` (both strands of each stranded library
summed).

| Key | Meaning |
|---|---|
| `description` | Cerberus target description, e.g. `'RNA:K562'` (`description` column of the track table) |
| `experiments` | ENCODE experiment accessions; alone they name the biosample, with `description` they restrict it |
| `permutation_experiments` | Experiments kept in the permutation category |
| `gradient_categories` | List of `{assay_title, tracks}`, replacing the rule's gradient categories |
| `permutation_category` | One `{assay_title, tracks}`, replacing the rule's permutation category |

One of `description` or `experiments` is required. The code never chooses,
ranks or suggests a biosample. When Cerberus has no RNA track of the
experimental biosample, a substitute is a scientific choice that you make
and report. Within the biosample the manuscript rule applies:

| Tracks of the biosample | Gradient categories | Permutation category | Precedent |
|---|---|---|---|
| One assay with unstranded tracks | Every stranded assay as `gene_strand`, plus that `unstranded` assay | The `unstranded` assay | K562, GM12878, HCT116, Jurkat |
| No unstranded track, one stranded assay | That assay as `gene_strand` and `strand_sum` | Its `strand_sum` | WTC11; the research teloHCASMC, astrocyte, mesoderm, endothelial and TeloHAEC cohorts |
| Unstranded tracks in several assays, or several stranded assays without unstranded tracks | Error listing the candidates | Error | Set the categories explicitly |

Each category averages libraries within an experiment, then experiments.
Preparation also stops with the candidate list when a description alone
covers several biosamples (biosample summary or ENCODE classification), a
non-released file or experiment, or an experiment with fractionated, treated
or genetically modified libraries; list the `experiments` to use. For
example, `'RNA:astrocyte'` covers a primary and an iPSC-derived experiment. Unpaired
stranded libraries and unstranded libraries with several tracks are errors.
The pilot runs both methods, so both category sets must be determined even
when one method is requested.

The rule reproduces the manuscript categories for the five manuscript
descriptions (`RNA:K562`, `RNA:GM12878`, `RNA:HCT116`,
`RNA:Jurkat, Clone E6-1`, `RNA:WTC11`). The manuscript WTC11 cohort is
`experiments: [ENCSR450EXF, ENCSR673UKZ]` with
`permutation_experiments: [ENCSR450EXF]`: ENCODE later revoked the
ENCSR673UKZ signal file (ENCFF118IXU, tracks 4141/4142) and relabelled its
libraries unstranded, so `'RNA:WTC11'` alone stops. The manuscript WTC11
gradient predates the revocation and reads tracks 4141/4142 as a stranded
pair; the published scores keep that selection. New cohorts that want only
released tracks list `experiments: [ENCSR450EXF]`. Review the selection
before scoring:

```bash
python workflow/scripts/scoring/select_tracks.py --model cerberus \
    --description 'RNA:WTC11' --experiments ENCSR450EXF,ENCSR673UKZ \
    --permutation-experiments ENCSR450EXF --output cerberus_tracks.tsv
```

The TSV has one row per track of the biosample with `assay_title`, `strand`,
`experiment`, `file_status`, the library flags, `gradient_categories` and
`permutation_category`. Without `--methods` an undetermined rule still lists
the tracks. The shipped table covers the 1,446 ENCODE RNA-seq tracks of the
human head; the recount3, Tabula Sapiens and single-cell `rna3` heads have no
ENCODE library metadata and are not offered.

| Setting | Value |
|---|---|
| Model | Eight checkpoints `f0c0`-`f7c0`, 786,432 bp input, 32 bp bins, forward orientation only, bfloat16 |
| Readout | `sum_sqrt` inverse with the track scale from the table; 32 bp exon-overlap weights of the GENCODE v46 exon union |
| Permutation | Midpoint center, ten 2 kb dinucleotide shuffles frozen at preparation, seed 42, shared by all checkpoints |
| Gradient | Dual gene-edge windows with 5 kb padding; Gaussian (sigma 300) score divided by the window-mean attribution |
| Pilot | `PILOT_SIZE` (8) frozen pairs covering both strands, both window types, ineligible pairs and the longest gene |

Each cohort has its own prepared directory and its own pilot and production
stores. Production requires that cohort's completed pilot with a matching
code and configuration signature. Score rows carry `pair_id`, `cohort`,
`cell` (the cohort `cell_type`), `gene_id`, `chrom`, `start`, `end`, `name`,
`gene_symbol`, `is_within_context` and `failure_reason`; permutation adds
`mean_lfc`, `score_oriented = -mean_lfc`, `std_lfc`, `n_permutations`, and
gradient adds `normalized_score`, `raw_score`, `mean_abs_gradient`,
`score_window`. Unlike AG1, pairs whose gene is absent from GENCODE v46 keep
a row with `failure_reason = missing_annotation`. Join them to `inputs/pairs.tsv` on
`element_chr, element_start, element_end, gene_id`. The
[score contracts](scoring.md#score-contracts) define the reductions.

## AlphaGenome 2

AlphaGenome 2 (AG2) weights are not released. Every AG2 prediction is a call
to the hosted service through the `alphagenome` 2.0.0 client with
`ModelVersion.ALL_FOLDS`, made with your own API key. Each method has a call
stage, which needs the client, a key and network access, and a reduce stage,
which turns the stored calls into scores on CPU without either. The scorers
are `workflow/scripts/scoring/alphagenome2_{permutation,gradient}.py` and the
package `workflow/scripts/scoring/alphagenome2/`.

### API keys

Keys are yours; the repository holds none. Give them in one of two ways:

| Source | Form | Precedence |
|---|---|---|
| `config/local.yaml` (ignored by Git) | `alphagenome2: {api_key_files: [/path/to/key_1, ...]}`, one key per file | Used when set |
| Environment | `SMB_ALPHAGENOME2_API_KEYS=<key>[,<key>...]` in the shell that runs Snakemake | Used when no key file is configured |

Without a key the call stage stops before its first request (exit code 2).
Keys are read into memory only. They are never printed, logged, hashed or
written; error texts pass through a redactor, and records name keys by index
and count. Key file paths appear in the rendered commands; key contents do not.
The same key may not be listed twice.

### Cohort section

```yaml
  my_wtc11_screen:
    pairs: data/my_wtc11_screen.tsv.gz
    cell_type: WTC11
    methods: [ag2_permutation, ag2_gradient]
    ag2:
      arms: [proxy_rna, cond_rna, proxy_sc, cond_sc, cond_den]
      condition: 'EFO:0009747'
      conditioning:
        anndata: data/my_wtc11_raw_counts.h5ad
        cells: {obs_column: sample, values: [day0]}
        # layer: counts
        # gene_ids: gene_id
        # name: my_wtc11_day0
      proxy_rna_track: {protocol: total RNA-seq-encode-paired-ended, strand: '.'}
      cond_rna_track: {protocol: total RNA-seq-encode-paired-ended, strand: '.'}
      # shards: 4
```

| Key | Required | Meaning |
|---|---|---|
| `arms` | Yes | Any of `proxy_rna`, `cond_rna`, `proxy_sc`, `cond_sc`, `cond_den`; each requested method runs every listed arm |
| `condition` | With a `proxy_*` arm | AG2 reference condition: an ontology CURIE (`EFO:0002067`) or a composite term (`UBERON:0002257_CL:0002592`), your choice |
| `conditioning.anndata` | With a `cond_*` arm | AnnData (`.h5ad`) of raw UMI counts |
| `conditioning.cells` | With a `cond_*` arm | `all`, `{obs_column: <column>, values: [...]}` or `{barcodes: <file, one barcode per line>}`, your choice |
| `conditioning.layer` | No | Layer holding the raw counts (default `X`) |
| `conditioning.gene_ids` | No | `var` column of gene identifiers (default `var_names`) |
| `conditioning.name` | No | `cell_condition_name` of the calls (default: the cohort name); it suffixes conditioned track names |
| `proxy_rna_track` | With `proxy_rna` and `ag2_permutation` | `{protocol, strand}`: the `RNA_SEQ` track summed by permutation; `strand` is `.` (unstranded) or `gene` (the target gene's strand) |
| `cond_rna_track` | With `cond_rna` and `ag2_permutation` | As `proxy_rna_track`, among the conditioned tracks |
| `shards` | No | Permutation call shards, default 1 (see [execution](#execution)) |
| `preset` | No | A manuscript setting set from `config/scoring/runs.yaml` (see [manuscript settings](#manuscript-settings)); excludes every key but `shards` |

The code never chooses a condition, conditioning cells or a permutation
track. A condition that is not the experimental biosample, and the cell
selection, are scientific choices that you make and report. The protocol is
the AG2 track name without its condition prefix, for example
`polyA plus RNA-seq-encode-paired-ended`. AG2 splits ENCODE libraries by
endedness, so one AG1 track can correspond to several AG2 tracks. Gradients
need no track key: the server chooses their tracks.

| Arm | Conditioning of every call | Gradient readout | Permutation readout |
|---|---|---|---|
| `proxy_rna` | `condition=<condition>` | `RNA_SEQ` | One `RNA_SEQ` track summed over the exon union |
| `cond_rna` | `cell_conditioning=<256 cells>, cell_condition_name=<name>` | `RNA_SEQ` | One conditioned `RNA_SEQ` track summed over the exon union |
| `proxy_sc` | `condition=<condition>` | `SC_GENE_EXPRESSION` | Target gene, mean of the 7 protocol channels on the gene strand |
| `cond_sc` | `cell_conditioning`, `cell_condition_name` | `SC_GENE_EXPRESSION` | As `proxy_sc` |
| `cond_den` | `cell_conditioning`, `cell_condition_name` | `SC_GENE_EXPRESSION_DENOISED` | Target gene, the denoised channel on the gene strand, read from the `cond_sc` calls |

Every request also carries `organism=HOMO_SAPIENS`; the client sends the
pinned model version. `SC_GENE_EXPRESSION_DENOISED` exists only with cell
conditioning.

### Request identities

AG2 track identities are request-local: the server returns track metadata
with each response, conditioned tracks are named after the conditioning set
(`<protocol>_<name>`), and gradient tracks are chosen by the server. List
what each arm will request and match before calling:

```bash
python workflow/scripts/scoring/select_tracks.py --model ag2 \
    --ag2-settings '{"arms": ["proxy_rna"], "condition": "EFO:0002067",
                     "proxy_rna_track": {"protocol": "polyA plus RNA-seq-encode-paired-ended", "strand": "."}}' \
    --output ag2_tracks.tsv
```

The TSV has one row per arm and method with the `endpoint`,
`requested_outputs`, the conditioning label, the permutation `track_name`
and `track_strand`, the reduction (`identity`) and where it is checked. With
`--metadata` naming the `RNA_SEQ` table of the client's `observed_metadata()`
(saved as parquet or TSV, columns `name`, `strand`, `biosample_curie`,
`imputation_mode`), the proxy track is checked against the condition's
observed tracks and those tracks are listed as candidates. Without it, and
always for conditioned tracks, the call stage checks the track: a name and
strand that do not match exactly one track of the response, or a reference
track that is not observed, stop it with the response's track list. The cohort
route writes the same table to `alphagenome2/tracks.tsv`. Gradient track sets
are recorded per gene in `gradient/<arm>/genes.tsv` as JSON lists.

### Gradient calls and reduction

One call per target gene and arm, in first-occurrence order of the pairs
table:

```text
predict_interval_gradients(gene_id=<unversioned Ensembl ID>, organism=HOMO_SAPIENS,
    requested_output=<arm readout>, sequence_length=1048576,
    condition=<condition> | cell_conditioning=<AnnData>, cell_condition_name=<name>)
```

The request has no window and no track field. The server centres the
1,048,576 bp interval on the gene's median TSS over its transcripts, N-pads
positions past chromosome ends, chooses the tracks (for `RNA_SEQ`, the
condition's tracks on the gene strand plus unstranded tracks) and takes the
gradient of `log(mean_t S_t + 1e-6)`, `S_t` being track `t` summed over the
gene's exons. The response holds the interval, the target gene record, the
track metadata, the objective (`scalar_score`) and the mean-centred gradient
times the one-hot input (1,048,576 x 4, float32; one nonzero channel per base,
zero at N). Every `gene_id` of the table is sent, including genes absent from
GENCODE v46; a gene the server cannot resolve (`INVALID_ARGUMENT`, "not found
in the gene annotation") gets `failure_reason = gene_not_in_server_annotation`.

| Step | Computation |
|---|---|
| Contribution | `c_i` = sum over the 4 channels (float32) |
| Window mean | `mean_abs_gradient` = mean of `abs(c_i)` over all 1,048,576 positions, N padding included (float64) |
| Stored | `mean_abs_gradient`, interval, target gene, track lists, `scalar_score` and the signed `c` over `[m - 1200, m + 1200)` for every element midpoint `m = (start + end) // 2` of the gene's pairs |
| Gaussian | `raw_score` = sum of `w_j abs(c_j)` over the 2,400 positions, `w_j` proportional to `exp(-0.5 ((j - m) / 300)^2)` and normalized to sum 1 (float32); `raw_score_signed` uses signed `c` |
| Normalization | `normalized_score = raw_score / (mean_abs_gradient + 1e-10)` |
| Context | Scored only when the element and the full 2,400 bp Gaussian interval lie in the non-padded part of the returned interval (the AG1 rule); otherwise NaN and `failure_reason = out_of_context` |

These are the AG1 Gaussian and normalization steps. The objective differs
from AG1, which averages `log(S_t + 1e-8)` over tracks and does not
mean-centre; the AG2 objective weights each track by its share of the total.
Score rows carry `chr, start, end, element_id, TargetGene,
TargetGeneEnsemblID`, the returned gene coordinates, `distance`, `CellType`,
`context_window` (1,048,576), `ontology_curie` (proxy arms), `context_start`,
`context_end`, `tss_coordinate` (the interval centre), `raw_score`,
`raw_score_signed`, `normalized_score`, `mean_abs_gradient`,
`is_within_context`, `score_window` (`center` or `none`), `failure_reason`,
`arm`, `readout`, `conditioning`, then the input columns.

### Permutation calls and reduction

Plan (CPU). Pairs keep the order of `inputs/pairs.tsv`. The AG1 permutation
geometry and seed stream are replayed with the AG1 functions: midpoint centre
`(element midpoint + gene-body midpoint) // 2`, the smallest of
131,072/262,144/524,288/1,048,576 bp whose half-width covers the element and
every exon-union boundary plus 5 kb, one `random.Random(42)` for the table,
and ten draws per AG1 window group that reaches the permutation loop, in group
order. Each pair then uses the smallest AG2 length meeting the same rule among
131,072, 524,288 and 1,048,576 bp. AG2 does not accept 262,144 bp, so those
pairs use 524,288 bp. The shuffled region is the 2,000 bp centred on the
element midpoint; it lies at least 5 kb inside both windows, so the ten
alternates are the AG1 ones: alternate `k` is the dinucleotide shuffle of the
region with `random.Random(seed_k)`. Pairs outside every context, or whose
element leaves the genomic part of the window, are `out_of_context`; pairs
whose gene is absent from GENCODE v46 are `missing_annotation`.

| Arm | Calls per pair | Request |
|---|---|---|
| `proxy_rna`, `cond_rna` | 1 reference (shared by pairs with the same window and gene) and 10 alternates | `predict_sequence(sequence=<N-padded hg38 window, alternates with the 2 kb replaced>, organism=HOMO_SAPIENS, requested_outputs=[RNA_SEQ], <conditioning>)` |
| `proxy_sc` | 10 | `predict_variant(interval=Interval(chrom, window_start, window_start + L), variant=Variant(chrom, window_start + lo + 1, <reference 2 kb>, <alternate 2 kb>), organism=HOMO_SAPIENS, requested_outputs=[SC_GENE_EXPRESSION], condition=<condition>)` |
| `cond_sc`, `cond_den` | 10, shared | As `proxy_sc` with `requested_outputs=[SC_GENE_EXPRESSION, SC_GENE_EXPRESSION_DENOISED]` and `cell_conditioning`, `cell_condition_name` |

`lo` is the 0-based start of the 2 kb in the window; the variant position is
1-based. Each `predict_variant` response holds the reference and the
alternate prediction. The server does not serve single-cell outputs through
`predict_sequence`, and `RNA_SEQ` from `predict_variant` differs from
`predict_sequence` by 0.03 to 0.1%, so one LFC never mixes endpoints. Before
each call the window is rebuilt from the FASTA and checked against its plan
SHA-256, and the alternate against its hash, length, base and dinucleotide
counts and end bases.

| Step | Computation |
|---|---|
| RNA value | The response track whose name and strand match the arm's track (exactly one; observed for reference conditions), summed in float64 over the 1 bp GENCODE v46 exon union of the target gene in the window |
| SC value | The target gene's row, matched by unversioned Ensembl ID; mean of the channels on the gene's strand (7 for `SC_GENE_EXPRESSION`, 1 for the denoised output); all channels are kept in the call record. A gene missing from the response gives `failure_reason = target_gene_not_returned` |
| LFC | `lfc_k = log2(alt_k + 1e-8) - log2(ref_k + 1e-8)`; RNA arms use the pair's reference call, SC arms the reference of the same response |
| Scores | `mean_lfc` = mean over the 10 shuffles, `std_lfc` their sample SD, `score_oriented = -mean_lfc` |

These are the AG1 single-track formulas. Score rows carry `chr, start, end,
element_id, TargetGene, TargetGeneEnsemblID, CellType, arm, readout,
ontology_curie, conditioning_name, track_name, track_strand, gene_strand`,
the fixed settings (`center_strategy`, `shuffle_mode`, `permute_width`,
`seed`), `context_window`, `ag1_context_window`, `window_start`,
`edge_window`, `exon_bp`, `mean_lfc`, `score_oriented`, `std_lfc`,
`n_permutations`, `ref_log2_sum`, `mean_alt_log2_sum`, `perm_mean_lfcs`,
`is_within_context`, `failure_reason`, then the input columns. Every input
pair has a row. Use rows with `failure_reason = scored`.

### Conditioning cells

`scoring_prepare_cohort_alphagenome2_conditioning` runs
`alphagenome2_conditioning.py` in the AG2 environment:

| Step | Rule |
|---|---|
| Selection | The `cells` selection, in AnnData order; fewer than 256 cells is an error |
| Sampling | `numpy.random.default_rng(42).permutation(n_selected)[:256]`, kept in that order |
| Counts | `X` or `layer`; every stored value of the sampled cells must be a non-negative integer (raw UMI counts), else an error; cast to int32 CSR with explicit zeros removed |
| Genes | Mapped to GENCODE v46 (PAR_Y copies excluded): Ensembl IDs by unversioned ID when in v46, other names by a unique v46 `gene_name`; unmatched and ambiguous names and every copy of a duplicated ID are dropped; the script prints a warning with the dropped count, reasons and sampled-UMI share, and lists each dropped gene in `dropped_genes.tsv`; no mapped gene, or a sampled cell left without counts, is an error |
| Check | The client's `gene_counts_condition.from_anndata` (local, no call) |

The output `conditioning/cells.h5ad` has unversioned Ensembl IDs as
`var_names` and the barcodes as `obs_names`; `barcodes.tsv` and
`provenance.json` record the order, source rows, UMI totals and mapping
counts. `dropped_genes.tsv` (`source_row`, `source_id`, `reason`,
`sampled_umi`; header only when nothing is dropped) lists every source gene
left out, with reason `ensembl_not_in_v46`, `symbol_not_in_v46`,
`symbol_ambiguous` or `duplicated_id`; `uns["genes_dropped"]` holds the
counts per reason. Review it before calling: a large dropped UMI share
usually means `conditioning.gene_ids` names the wrong column. The client sends only the counts and gene IDs; the name is a client
label. Each call stage checks the file's SHA-256, 1 to 256 cells, positive
integer counts and unique gene IDs before calling.

### Execution

```bash
# CPU: pairs, request identities, conditioning cells (AG2 interpreter), permutation plan.
snakemake -s workflow/Snakefile -c1 scoring_prepare_cohorts
# API: inspect, then run the call and reduce jobs.
snakemake -s workflow/Snakefile -n inference_cohorts
snakemake -s workflow/Snakefile -j 4 inference_cohorts
```

| Setting | Value (research policy) |
|---|---|
| Calls in flight | At most 5 per key; three consecutive `RESOURCE_EXHAUSTED` errors drop that key to 1 |
| Retries | `RESOURCE_EXHAUSTED`, `UNAVAILABLE`, `DEADLINE_EXCEEDED`: backoff from 15 s, doubling, capped at 600 s, at most 8 attempts; any other status stops the job |
| Node stall | Permutation: 3 consecutive `DEADLINE_EXCEEDED`; both methods: a channel not ready within 120 s. The job commits its calls and exits 75 |
| Store | `calls.sqlite` per call set and shard (permutation) or arm (gradient); commits every 50 calls or 15 s |
| Resume | Rerun the same target. Committed calls are not repeated; a changed plan, pairs table, settings, conditioning file, client version or scorer code is refused |
| SIGTERM | No new calls; calls in flight finish and are committed; exit 75 |
| End repeat | The first call of each shard or arm is repeated at the end; agreement (relative 1e-5) is recorded in `complete.json` |

Gradient calls run in one job that uses every key at 5 calls each. A 1 Mb
`RNA_SEQ` response is about 50 MB and a compute node's traffic shares one
1 Gb/s link, so a node carries about 2.6 such calls per second whatever the
key count. Spread permutation calls over nodes with `ag2.shards`: shard `k`
uses keys `k, k + shards, ...` at 5 calls each when there are no more shards
than keys, and otherwise key `k mod n_keys` with `5 // ceil(shards / n_keys)`
calls, so concurrent shards never exceed 5 calls per key. Submit shards as
separate scheduler jobs (a cluster profile, or `snakemake -j <shards>`
inside an allocation per node). A job that exits 75 has its calls committed;
run it again, preferably on another node. The research runs took about 7.7
permutation calls per second over 16 nodes with four keys; each pair costs 11
`RNA_SEQ` calls or 10 single-cell calls.

### Manuscript settings

The deposited `alphagenome2_crispri_scores_v1` tables came from the research
published AG2 runs (RNA-gradient 2026-11-18, permutation 2026-11-20). Their settings
are the `alphagenome2` presets of `config/scoring/runs.yaml`:

| Preset | Condition | `proxy_rna` permutation track |
|---|---|---|
| `primary_K562` | `EFO:0002067` | `polyA plus RNA-seq-encode-paired-ended`, `.` |
| `heldout_GM12878` | `EFO:0002784` | `polyA plus RNA-seq-encode-paired-ended`, `.` |
| `heldout_HCT116` | `EFO:0002824` | `polyA plus RNA-seq-encode-paired-ended`, `.` |
| `heldout_Jurkat` | `CLO:0007045` | `polyA plus RNA-seq-encode-single-ended`, `.` |
| `heldout_WTC11` | `EFO:0009747` | `total RNA-seq-encode-paired-ended`, `.` |

Each used the `proxy_rna` arm of both methods. The permutation track is the
AG2 match of the AG1 unstranded track (571, 573, 577, 566, 586). To repeat a
deposited table, give a cohort the manuscript scorer input as its pairs, so
that the seed stream sees the same rows in the same order:

```yaml
  manuscript_k562_ag2:
    pairs: results/predictions/scoring/inputs/primary_K562.tsv
    cell_type: K562
    methods: [ag2_permutation, ag2_gradient]
    ag2: {preset: primary_K562, shards: 4}
```

`scoring_prepare_inputs` writes these inputs. The presets are not rule
routes; the manuscript scoring jobs are unchanged
(`tests/scoring/test_manuscript_invariance.py`). Hosted-model outputs can
change without a client change: the deposit records the client and model
selection, and no server checkpoint checksum was supplied. A change after
2026-12-01 shifted single calls by about 0.1%, which moved K562 permutation
`mean_lfc` by a median 1.8e-3, close to a typical score, while gradient scores
moved by at most 2.6%. The research code gives the same values as this
repository on the same day ([review](inference_validation.md)).

### Validation and limits

| Checked | Result |
|---|---|
| Plan against the original manuscript inputs, all 9,710 scoreable K562 and 2,284 held-out pairs | Identical failure reasons, windows, window SHA-256 (held-out), exon unions, seeds and all alternate hashes |
| Reducer on the saved manuscript calls against the deposited permutation scores | All 10,356 K562 and 2,460 held-out rows; scores agree within 1.8e-15 |
| Plan and reducer against the original teloHCASMC run (local test) | Identical call manifests for the four call sets; scores of all five arms agree within 1e-12 |
| Gradient eligibility and normalization against the deposit (fixture) | Equal on the fixture pairs |
| Request construction, reductions, key handling, concurrency, retries, stall and resume | Fake-client CPU tests (`tests/scoring/test_ag2_*.py`) |
| Live calls through the cohort rules on 2026-12-04: 51 K562 gradient genes, the first 50 K562 permutation window groups and 4 teloHCASMC pairs in all five arms ([review](inference_validation.md)) | Requests, windows, shuffles, tracks and conditioning cells exact; per-call values within 0.7% above a near-zero floor and gradient scores within 2.6% of the research runs; permutation `mean_lfc` differs by up to 5.4e-3 (median 1.8e-3 on K562) because the hosted model changed after 2026-12-01; resume repeats no committed call. Run the same day, the research code and this repository give bit-identical K562 permutation, gradient and sequence-edit values |

Not checked: live calls beyond the review subsets, including sharded
permutation; gradient arrays against the research runs, which stored no gradients; `predict_variant` on windows that
cross a chromosome end (no research run had one); conditioned arms on cohorts
outside the tested teloHCASMC cohort. The research conditioning sets built from Ensembl-indexed
matrices kept valid IDs absent from GENCODE v46 (26 of 20,048 genes for the
WTC11 days, 230 of 62,710 for teloHCASMC; at most 0.05% of UMIs); this
preparation maps every gene to v46, so such genes are dropped.
