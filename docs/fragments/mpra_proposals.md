# MPRA proposals for coordinator-owned files

1. `figures/figure_2/render.py` (assembly): place `results/figures/figure_2/2e`-`2i`
   from `render_mpra.py` at 38 x 51 mm (2e) and 34 x 51 mm (2f-i), letters added by
   the assembly. The six-promoter key sits inside 2i.
2. `figures/figure_2/caption.md`: the v16 legend for (e) says "Promoter-responsiveness
   model"; the current panel is the reporter cartoon plus the MPRA equal-compatibility
   reconstruction (miniature of S3d). Suggested text: "(e) Reporter assay schematic and
   equal-compatibility reconstruction, Expr = P_basal * E_act, of measured MPRA
   expression (5,592 203Ex78P pairs). Colors mark six promoters, keyed in (i)."
   (h) is correct. (i) could add "(5,592 pairs; in-sample reconstruction)".
3. `config/config.yaml`: no change; `benchmarks.mpra` already points to
   `config/benchmarks/mpra.yaml`.
4. `workflow/scripts/common/`: no shared helper needed. `figures/_shared/style.py`
   could optionally register mathtext fonts (`mathtext.fontset: custom`) so italics in
   gene labels use the same family; `mpra_plotting.setup()` does this locally.
5. Root `README.md`/`docs/reproduction.md`: MPRA reproduces with
   `snakemake -s workflow/Snakefile -c1 mpra_figure_2 mpra_figure_s3` in about 30 s.
6. Render rules set `MPLCONFIGDIR=results/.cache/matplotlib` so matplotlib does not
   write a font cache to `$HOME`; the coordinator may want this globally.
7. v16 Results R4 conflates host-specific basal estimates with their equal-host
   means. S3k/o use 3,419 host values with Pearson r=0.071252; S3n uses 325
   promoter/library means with r=0.377688. The selected numerical tables are
   unchanged. Reconcile the sentence reporting mean basal as r=0.07.
