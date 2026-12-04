# Scoring new sequence edits

This guide scores sequence edits at any locus with the manuscript's
native-profile methods for AlphaGenome (AG1), Cerberus and AlphaGenome 2
(AG2). Each edit is a reference interval, its replacement and a target gene.
The readout is the target gene's RNA signal summed over its GENCODE v46 exon
union, as for the manuscript PPIF RNA series. Outputs are one effect row per
edit and model. Comparing effects with measurements is left to you; the
manuscript statistics (`sequence_edits_*` rules) are PPIF-specific.

The PPIF THP-1 CAGE readout, Borzoi and Enformer stay manuscript-only
([sequence-edit benchmark](benchmarks/sequence_edits.md)). Enhancer-gene
tables are scored with [scoring new data](scoring_new_data.md).

| Method | Model | Members | Readout |
|---|---|---|---|
| `ag1_rna` | AG1, local weights | 1 checkpoint x 2 orientations | Your ontology's `rna_seq` tracks |
| `cerberus_rna` | Cerberus, local weights | 8 checkpoints x 2 orientations | Your biosample's ENCODE RNA tracks |
| `ag2_rna` | AG2, hosted API, your key | 2 orientations per arm | One `RNA_SEQ` track per arm (`proxy_rna`, `cond_rna`) |

## Quick start

Define `edit_cohorts.<name>` with your edit table, model and assay selection as in the [edit-set example](#edit-sets). Set the reference paths below. The preparation step validates edits on CPU and writes the per-allele sequence hashes and masks. Inspect these before running the model.

```bash
snakemake -s workflow/Snakefile -c1 prepare_edit_cohorts
snakemake -s workflow/Snakefile -n inference_edit_cohorts
snakemake -s workflow/Snakefile -c1 inference_edit_cohorts
```

Join the resulting [effects table](#outputs) to your measurements by `edit_id`. The AG1 and Cerberus user-defined edit routes have CPU preparation checks. Their GPU comparisons used the manuscript PPIF routes. [Validation results](inference_validation.md)

## Inputs

| Input | Configuration key | Notes |
|---|---|---|
| Edit table | `edit_cohorts.<name>.edits` | Schema in [input formats](input_formats.md#user-sequence-edits) |
| Cohort file | `scoring.cohorts` in `config/local.yaml` | The file of [scoring new data](scoring_new_data.md); template [cohorts.example.yaml](../config/scoring/cohorts.example.yaml) |
| hg38 FASTA with `.fai` | `reference.hg38_fasta` | |
| GENCODE v46 parquet | `reference.gencode_v46_annotation` | Gene records, TSS, exon unions, symbol resolution |
| AG1 track metadata | `reference.alphagenome_track_metadata_human` | Lists the ontology's `rna_seq` tracks |
| AG1 and Cerberus runner | `sequence_edit_inference.{ag,cerberus}.{checkpoints,params,python}` | The manuscript sequence-edit settings ([benchmark](benchmarks/sequence_edits.md#opt-in-preparation-and-inference)); Cerberus needs `params` and its eight checkpoints |
| Cerberus track table | Shipped: `resources/reference/scoring/cerberus_rna_tracks.tsv` | ENCODE RNA-seq tracks of the Cerberus human head |
| AG2 interpreter and keys | `software.alphagenome2_python`; `alphagenome2.api_key_files` or `SMB_ALPHAGENOME2_API_KEYS` | As for [AG2 cohorts](scoring_new_data.md#api-keys) |
| AG2 conditioning cells | `edit_cohorts.<name>.ag2.conditioning` | AnnData of raw counts, for `cond_rna` |

The unpacked [data deposit](https://doi.org/10.5281/zenodo.24738764) contains
the GENCODE annotation and human AG1 track metadata under `inference_setup/reference/`.

## Edit sets

Edit sets are the `edit_cohorts` section of the user cohort file. One file
holds `cohorts`, `edit_cohorts` or both, so user data is named once in
`config/local.yaml` and both sections share the strict loader (unknown and
duplicate keys are errors) and the model-section validators of
`workflow/scripts/scoring/cohorts.py`.

```yaml
version: 1
edit_cohorts:
  my_locus_edits:
    edits: data/my_edits.tsv
    anchor: edit
    methods: [ag1_rna, cerberus_rna, ag2_rna]
    ag1:
      ontology_curie: 'CL:0001054'
      tracks: gene_strand
    cerberus:
      description: 'RNA:CD14-positive monocyte female'
      tracks: gene_strand
    ag2:
      arms: [proxy_rna]
      condition: 'UBERON:0000178_CL:0001054'
      proxy_rna_track: {protocol: polyA plus RNA-seq-encode-paired-ended, strand: gene}
```

| Key | Required | Meaning |
|---|---|---|
| `edits` | Yes | Edit table (relative paths resolve from the repository root) |
| `anchor` | Yes, no default | `edit` or `tss` ([anchor](#anchor)) |
| `methods` | Yes | Any of `ag1_rna`, `cerberus_rna`, `ag2_rna`; each needs its section and each section its method |
| `ag1.ontology_curie` | With `ag1_rna` | AG1 ontology term, validated as in scoring cohorts |
| `ag1.tracks`, `cerberus.tracks` | With the method | `gene_strand`, `unstranded` or a list of track indices ([tracks](#tracks)) |
| `cerberus.description`, `cerberus.experiments` | One or both | Cerberus RNA biosample, validated as in scoring cohorts |
| `ag2.arms` | With `ag2_rna` | `proxy_rna`, `cond_rna` or both |
| `ag2.condition`, `ag2.conditioning` | With `proxy_rna`, `cond_rna` | As in [AG2 cohorts](scoring_new_data.md#cohort-section) |
| `ag2.proxy_rna_track`, `ag2.cond_rna_track` | With the arm | `{protocol, strand}`, strand `.` or `gene` |

The single-cell arms (`proxy_sc`, `cond_sc`, `cond_den`) return gene-level
values, not profiles, and were never used for edits; they are not offered.
AG2 presets and shards do not apply to edit sets.

## Anchor

Every input of an edit is centred on one position; the window starts at
`anchor_position - L / 2` (`L` the model input length).

| Anchor | Position | Manuscript precedent |
|---|---|---|
| `edit` | `edit_site`, else `start` | Promoter Variant-EFFECTS inputs are centred on the source editing site: the hg19 VariantID position lifted to hg38 (`anchor_hg38`). For 46 of 124 promoter alleles this is 1 bp left of the trimmed hg38 `start`; `edit_site` reproduces those windows |
| `tss` | The target gene's TSS | Enhancer Variant-EFFECTS and SWAP-seq inputs are centred on the PPIF TSS, chr10:79,347,468 |

The TSS is the 5' end of the GENCODE v46 gene record: `gene_start` on the plus
strand, `gene_end - 1` on the minus strand (0-based). The gene record spans
all transcripts, so for a gene with several TSSs this is the most upstream
transcript start. This is the manuscript rule: the research builder asserts
that the PPIF TSS equals the gene record start, the first of PPIF's
transcript starts (79,347,468, 79,347,499, 79,347,657). The scoring module has
no TSS rule of its own; its windows use gene records and exon unions. The AG2
gradient server centres on the median TSS; that rule is not used here.

## Tracks

Tracks are your choice. List them before scoring; the rules below never
search other biosamples.

```bash
python workflow/scripts/scoring/select_tracks.py --model ag1 \
    --metadata /path/to/track_metadata_human.parquet --ontology-curie CL:0001054 \
    --edit-tracks gene_strand --output ag1_tracks.tsv --edit-output ag1_tracks.json
python workflow/scripts/scoring/select_tracks.py --model cerberus \
    --description 'RNA:CD14-positive monocyte female' --edit-tracks gene_strand \
    --output cerberus_tracks.tsv --edit-output cerberus_tracks.json
python workflow/scripts/scoring/select_tracks.py --model ag2 \
    --ag2-settings '{"arms": ["proxy_rna"], "condition": "UBERON:0000178_CL:0001054",
                     "proxy_rna_track": {"protocol": "polyA plus RNA-seq-encode-paired-ended", "strand": "gene"}}' \
    --output ag2_tracks.tsv --edit-output ag2_tracks.json
```

| Rule | Readout tracks | Stops when |
|---|---|---|
| `gene_strand` | The single track on the target gene's strand | A strand has zero or several tracks and an edit's gene is on it |
| `unstranded` | The single unstranded track | Zero or several unstranded tracks |
| `[i, j, ...]` | These indices for every edit | An index outside the ontology or biosample |

The TSV lists the candidate tracks with `edit_plus_strand_genes`,
`edit_minus_strand_genes` and `saved_output`. The model also saves each
readout track's strand partner, which reverse-complement restoration needs
(AG1: same `track_name` and `biosample_name`, opposite strand; Cerberus:
`strand_pair`). Several readout tracks are summed, as the manuscript sums its
selected tracks. For AG2 the request-local identity is checked against each
response ([AG2 track identities](scoring_new_data.md#request-identities)); a
`gene` strand saves the `+` and `-` tracks.

| Model | Manuscript RNA proxy | Edit-set equivalent |
|---|---|---|
| AG1 | Track 41, CD14 monocyte polyA plus RNA-seq, `+` | `ontology_curie: 'CL:0001054'`, `tracks: gene_strand` |
| Cerberus | Track 3319, `RNA:CD14-positive monocyte female`, `+` | `description: 'RNA:CD14-positive monocyte female'`, `tracks: gene_strand` |
| AG2 | `UBERON:0000178_CL:0001054_polyA plus RNA-seq-encode-paired-ended`, `+` | `proxy_rna`, that condition, `{protocol: polyA plus RNA-seq-encode-paired-ended, strand: gene}` |

## Method

Every step is the manuscript's; the PPIF settings are replaced by the edit's
anchor, gene and tracks.

| Step | AG1 | Cerberus | AG2 | Manuscript precedent |
|---|---|---|---|---|
| Input length | 1,048,576 bp | 786,432 bp | 1,048,576 bp (the AG1 inputs) | `inference_runs.json` `ve_ag`, `ve_cerberus`; AG2 request manifests |
| Window | `anchor_position - L/2`, hg38, zero shift | same | same | `prepare_inference.py` |
| Assembly | Left boundary fixed; replacement inserted; native flank extended (deletion) or trimmed (insertion) at the right; identity edit must rebuild the reference | same | same | `native_sequence.assemble` |
| Orientations | Forward and reverse complement | same | same | All manuscript edit runs |
| Members | 1 checkpoint x 2 | 8 checkpoints x 2 (bfloat16) | 1 call x 2 per arm (`ALL_FOLDS`) | `members` in `config/benchmarks/sequence_edits.yaml` |
| Native output | 1 bp, `rna_seq` head | 24,576 bins of 32 bp, human head | 1 bp `RNA_SEQ` | Same runs |
| Strand restoration | Reverse bins; exchange strand partners | same | same | `seqedits.restore_reverse_complement` |
| Inverse transform | None | `sum_sqrt`: `(x + 1)^2 - 1`, then divide by `scale` (0.3); no hard-clip inverse | None | `seqedits.inverse_cerberus` |
| Mask | The gene's exon union: every GENCODE v46 exon of the version-stripped gene ID, merged; reference coordinates | same; edge bins weighted by overlap | same | PPIF exon union, 2,671 bp |
| Alignment | Alternate profiles in reference coordinates: shared replacement bases left-aligned, deleted bases contribute zero, excess inserted bases max-pooled at the anchor base; the mask is not moved when an edit overlaps it | same | same | `seqedits.aligned_integrate` |
| Readout | Sum of the readout tracks for the gene's strand | same | The arm's track | `reduce_profiles.py` |
| Ensemble | Reference and alternate sums averaged separately over members | same | same | `seqedits.construct_effects` |
| Pseudocount | `eps = 0.001 x` exon bases, added to both sums | same | same | RNA `pseudocount_per_reference_base` |
| Effect | `100 * expm1(log((alt + eps) / (ref + eps)))` | same | same | `percent_conversion` |

A gene whose exons overlap an edit keeps the reference mask and the alignment
above; the effect then includes lost or inserted exon signal, as for the
manuscript PPIF edits that overlap exon 1.

## Eligibility

| `failure_reason` | Meaning | Effect |
|---|---|---|
| `scored` | Edit inside the input and fully assembled; mask and its aligned image inside the output | Reported; `eligible` true |
| `edit_outside_input` | Out of wrapper (the edit, or its replacement plus native flank, does not fit) | NaN; reference-only sums kept as diagnostics |
| `readout_outside_input` | Part of the exon union (or its aligned image) lies outside the model output, or the gene is on another chromosome | NaN; no sums |
| `window_outside_chromosome` | An input would leave the chromosome; inputs are not N-padded | NaN |
| `missing_annotation` | Gene absent from GENCODE v46 | NaN |

The manuscript PPIF inputs never reach the last three cases. They are the
conservative reading for new loci: no partial exon union is summed and no
padding is invented.

## AlphaGenome 2 calls

`ag2_profiles.py` ports the manuscript AG2 driver on the client, keys,
retries and store of `workflow/scripts/scoring/alphagenome2`. Each job runs
one arm (manuscript preset: one condition label):

```text
predict_sequence(sequence=<input or its reverse complement>, organism=HOMO_SAPIENS,
    requested_outputs=[RNA_SEQ], condition=<condition> | cell_conditioning=<cells>, cell_condition_name=<name>)
```

| Setting | Value |
|---|---|
| Tracks | Each manifest track must match exactly one response track by name and strand; reference-condition tracks must be `observed` |
| Profiles | float32, `profiles/<arm>/<orientation>/<id[:2]>/<id>.npz`, bound to the manifest SHA-256 |
| Identity repeats | First input, forward, repeated before the bulk calls (rtol 1e-5, atol 1e-6; failure stops) and after them (recorded) |
| Concurrency and retries | Every configured key, at most 5 calls in flight per key; the sequence-edit retry rule (`RESOURCE_EXHAUSTED`, `UNAVAILABLE`, `DEADLINE_EXCEEDED` from 15 s, doubling to 600 s, 8 attempts) |
| Store and resume | `calls_<arm>.sqlite` records every committed call; a rerun repeats only uncommitted calls and refuses changed inputs, code or conditioning |
| Keys | Never printed, logged or recorded; exit 2 without a key; exit 75 when stopped or stalled |

## Commands

```bash
# CPU: check edits, list tracks, prepare inputs (and AG2 conditioning cells).
snakemake -s workflow/Snakefile -c1 prepare_edit_cohorts
# GPU and API: inspect, then run in suitable allocations.
snakemake -s workflow/Snakefile -n inference_edit_cohorts
snakemake -s workflow/Snakefile -c1 inference_edit_cohorts
```

These targets are separate from `scoring_prepare_cohorts` and
`inference_cohorts`, which stop when the file has no scoring cohorts. Neither
feeds a publication target.

## Outputs

Under `results/predictions/sequence_edits/cohorts/<name>/`:

| File | Contents |
|---|---|
| `inputs/edits.tsv`, `inputs/genes.json` | Checked edits with gene, TSS, `anchor_position` and `failure_reason`; exon unions |
| `<model>/tracks.tsv`, `<model>/tracks.json` | Candidate tracks; readout tracks per strand and saved tracks (`alphagenome`, `cerberus`, `alphagenome2`) |
| `<model>/prepared/` | `manifest.json`, `associations.json` (geometry, sequence hashes, masks, flags), `sequences/` |
| `alphagenome/profiles/`, `cerberus/profiles/` | Native profiles of `score_profiles.py` |
| `alphagenome2/profiles/` | AG2 profiles, call stores, identity records, `complete_<arm>.json` |
| `<model>/reduced/effects.tsv`; AG2 `alphagenome2/reduced/<arm>/effects.tsv` | One row per edit: `edit_id`, `gene_id`, `model`, `arm`, `n_members`, member-averaged `reference_sum` and `alternate_sum`, `pseudocount`, `ln_fc`, `effect_percent`, `eligible`, `failure_reason`, `tss_deleted`, `reference_mask_bp`, window and sequence IDs, then the input columns |
| `<model>/reduced/member_sums.tsv.gz` | One row per edit and member |

Rows keep the edit table order and join to it on `edit_id`. Use rows with
`failure_reason = scored`.

## Manuscript AG2 preset

`inference_sequence_edits_ag2_{prepare,calls,reduce}` reproduce
`ag2_prime_editing_v1`: AG2 manifests on the AG1 inputs with the deposited
`<study>_selected_tracks.tsv`, calls for `thp1` (`EFO:0001253`, CAGE) and
`cd14` (`UBERON:0000178_CL:0001054`, `RNA_SEQ`; Variant-EFFECTS also `DNASE`),
and the manuscript readout: THP-1 CAGE summed over both hCAGE strands in the
768 bp window and CD14 RNA (the AG1-41 equivalent) over the PPIF exon union.
The output `reduced/<study>_ag2/member_sums.parquet` has the deposited schema.
CAGE exists only in this preset.

## Validation and limits

| Checked | Result |
|---|---|
| User edit sets from the released PPIF alleles (`tests/sequence_edits/test_edit_cohort_equivalence.py`, local) | All 686 AG1 and 686 Cerberus constructs: reference and alternate SHA-256, window start, context, wrapper and TSS-deletion flags equal the manuscript associations; masks are the 2,671 bp exon union; rules select tracks 41 and 3319 |
| Manuscript jobs with and without edit sets (`tests/sequence_edits/test_manuscript_invariance.py`) | Unchanged against the recorded jobs |
| Manuscript preparation before and after this route | Byte-identical manifests, associations and sequences for all eight study/model datasets |
| AG2 reduction on saved manuscript AG2 profiles (fixture, and all 2,892 profiles locally) | Member sums bitwise equal to `ag2_prime_editing_v1` |
| AG2 request construction, track checks, resume, identity repeats, keys and the 5-call cap; RNA reduction | Fake-client and mock-backend CPU tests (`tests/sequence_edits/test_edit_cohorts.py`) |

Not checked: GPU or live API runs of the user routes, and loci other than
PPIF. Exon unions that do not fit the input around the anchor (for `tss`,
genes longer than half an input) are ineligible rather than partially read.
