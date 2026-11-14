# CTCF insertion architectures

CTCF placement separates predicted occupancy/contact from downstream RNA
responses. Figure 2j-n compares Car2 perturbations and ten additional K562
loci; selected S4a shows Car2 CTCF profiles and S4b shows the human loci.
The chosen S4 is the research `supplementary/S_4/draft_s4.svg` composition.

| Panel | Analysis output | Quantity |
|---|---|---|
| 2j | `figures/figure_2/assets/ctcf_architectures_2j.svg` | Eight cassette architectures |
| 2k | `results/ctcf/car2/expression.tsv`, `simulation/car2_selected.tsv` | Observed reporter, predicted native RNA and simulated Q, each normalized to its own CE1-deleted no-cassette baseline |
| 2l | `results/ctcf/car2/contact.tsv`, `simulation/car2_selected.tsv` | Predicted contact-enrichment FC versus simulated bridged-time B FC |
| 2m | `results/ctcf/human/rna_summary.tsv` | Native-background RNA FC, mean +/- SEM across ten loci |
| 2n | `results/ctcf/human/contact_summary.tsv` | Native-background contact log-enrichment difference, mean +/- SEM across ten loci |
| S4a | `results/ctcf/car2_chip/` | Car2 ChIP track 96 signed difference relative to deltaCE1 |
| S4b | `results/ctcf/human/*_per_locus.tsv`, `simulation/human_selected.tsv` | Native/scrubbed per-locus contact FC and RNA FC beside simulation |

## Inputs and conventions

Release IDs and source selection are in `config/release/ctcf.yaml`; checksums
are in `resources/manifest.tsv` after merging the CTCF fragment. Artifacts
start with condition-level readouts plus exon values, contact pixels,
construct intervals, cassette DNA and simulation trajectory counts. Frozen
publication tables in `figures/*/source_data/` only verify downstream outputs.

Coordinates are 0-based half-open. P/E cassettes face inward toward the
promoter-enhancer interval, while I contains divergent blocks. Exact
alternate edit strings, including frozen scrub realizations, permit input
reconstruction from hg38/mm10 FASTAs without research scripts or RNG replay.
Every edit hash and every assembled 1 Mb sequence hash must match the release.

Car2 RNA uses mouse ES-Bruce4 polyA+ plus-strand track 26 and the Car2 exon
union. Human RNA uses K562 polyA+ track 119 for plus-strand genes and 390 for
minus-strand genes. Its mask unions GENCODE v46 exons from transcripts whose
TSS is within 500 bp of the nominated TSS. The generic inference output can
contain both human tracks; downstream selection must keep the gene strand.

RNA ratios are formed within each locus/background before averaging. No
pseudocount is used. Contact averages all overlapped 2,048 bp pixels in the
enhancer-by-promoter block, preserving float32 mean accumulation. Human track
2 is HCT116 used as a K562 proxy; Car2 uses mouse track 3. Fig2n displays the
condition-minus-control mean in model log-enrichment units. Fig2l/S4b display
its exponential, retaining the source's natural-log inference. This FC is
distinct from the simulation's normalized fraction of bridged time.

Car2 ChIP profiles are mapped to the common P_E_I58 allele through the edits
and interpolated at common bin centers. Where inserted sequence is absent,
the source junction value is used. Signed differences are retained. S4's
horizontal display spacing is nonlinear to match the original cartoons.

## Execution

```bash
python workflow/scripts/release/stage_ctcf.py --out results/release
snakemake -s workflow/Snakefile -c1 ctcf_car2_readouts ctcf_human_readouts \
  ctcf_simulation_summary ctcf_chip_profiles ctcf_verify_constructs
snakemake -s workflow/Snakefile -c1 ctcf_figure_2 ctcf_figure_s4
python workflow/scripts/ctcf/compare_reference.py --ctcf results/ctcf \
  --figures figures --out-dir results/ctcf/reference_comparison
```

The staging command is author-only. All subsequent steps consume releases.
To reconstruct inference inputs, configure hg38/mm10 FASTA and metadata paths
as shown in `config/scoring/local.example.yaml`, then request
`snakemake -s workflow/Snakefile -c1 ctcf_prepare_inputs`. Opt-in
`inference_ctcf_rna`, `inference_ctcf_contact` and `inference_ctcf_chip`
rules (aggregate target `inference_ctcf`) prepare predictions in `results/ctcf/predictions/`; select a concrete
output filename to instantiate wildcard rules. These rules are never required
by paper targets. Every inference command also supports `--prepare-only`.
GPU execution and prediction equivalence of these adapters remain untested.

## Simulation

The released engine source wraps the vendored MIT-licensed LEF translocator
at revision `99a35e5b16af733ca9a13c3e0b9a62ed123bd7a2`. Selected settings:
2 Mb domain, 500 bp lattice, 13 cohesins, one active leg, 10 kb mean switching
distance, 110 kb processivity, capture 0.90, threshold 10 kb and rosette weight
0.20. Car2 includes a weak barrier 1 kb upstream of the TSS (capture 0.20).
Human geometries omit endogenous barriers and competing enhancers.

`Q=(ordinary + 0.2*rosette)/measured` is the expression proxy;
`B=(ordinary + rosette)/measured` is bridged time. Counts are pooled over five
independent trajectories before baseline normalization. Percentile intervals
use 5,000 trajectory resamples, seed 20261105, with each baseline resample
shared across comparisons. They quantify simulation Monte Carlo uncertainty.

```bash
python workflow/scripts/ctcf/simulator/build_engine.py --out-dir results/ctcf/simulator/engine
python workflow/scripts/ctcf/simulator/smoke_check.py \
  --engine-dir results/ctcf/simulator/engine \
  --simulation-dir results/release/ctcf_cohesin_simulation_v1 \
  --out-dir results/ctcf/simulator/smoke
```

Building requires Cython, numpy headers and a C++17 compiler. A checksum-verified
prebuilt binary can be supplied with `--prebuilt/--expected-sha256` instead.
The smoke reproduces the first measurement block of one Car2 and one human
trajectory exactly; it does not rerun the full production simulations.

## Limits

Car2 P/E sequences and placements are documented approximations and omit
reporter tags. Experimental bars are digitized. Human contact uses a proxy
cell type; contact FC assumes a log base. Cassette insertion changes genomic
distance and the model's distance normalization. Simulation Q and B have no
calibrated conversion to RNA or spatial contact probability. Mouse ChIP
profiles do not establish occupancy at the human loci. The selected S4
reference exports and source selection are in the
[supplementary index](../../figures/supplementary/README.md).
