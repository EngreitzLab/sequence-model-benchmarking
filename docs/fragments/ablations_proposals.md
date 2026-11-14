# Ablations: proposals for coordinator-owned files

1. Staging scripts should write only their own files in shared figure
   directories. Ablation frozen tables can be restored with
   `python workflow/scripts/release/stage_ablations.py --frozen-only`.
2. `workflow/Snakefile`: `RESULTS` is absolute, so command-line targets
   given as relative paths (`results/...`) raise MissingRuleException.
   Either document absolute targets or define outputs relative to the
   working directory.
3. Figure S2 assembly: `results/figures/figure_s2/s2d.svg` and `s2f.svg`
   already contain the schematic (`figures/supplementary/figure_s2/assets/`)
   beside the plot; `s2d_plot.*` and `s2f_plot.*` are the plot-only exports
   with PNGs. Composite PNGs come from the assembly step.
4. Caption fixes for `figures/supplementary/figure_s2/caption.md` and the
   manuscript (see the ablations report): M7 still cites S2c for the
   translated-control panel (now S2d), S2e for composition (now S2f), S2f for
   distributed agreement (now S2g); the S2 legend (e) says "cohorts in c"
   (now d), (g) "conditions in e" (now f), and "Points in b,d,f ... 387 in b;
   351 in f" should read c,e,g / 387 in c / 351 in g. R3 cites
   "Supplementary Fig. 2b" for the CTCF insertions (Figure S4).
5. `resources/manifest.tsv`: merge `resources/manifest_fragments/ablations.tsv`
   and `resources/manifest_fragments/ablations_inference.tsv`. The latter adds
   one artifact, 113 files and 194,978,302 bytes of exact masks, pair inputs
   and scoring recipes. Merge the updated `ablations_datasets.tsv` fragment.
