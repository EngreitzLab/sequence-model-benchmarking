## Figure 2: Regulatory relationships in AlphaGenome predictions

**(a)** Model inputs and targets.

**(b)** Upper-triangle Spearman correlations within the shared-all K562 benchmarking subset: the same 9,053 links (433 positives and 8,620 negatives) for every model pair. Numbered row labels identify the models in the column headers.

**(c)** Cliff's delta between model-positive and model-negative calls for AlphaGenome and ENCODE-rE2G*<sup>DNase</sup>* at matched recall. P values compare the models within each feature by inverting the equal-tail percentile intervals from 10,000 paired target-gene bootstrap resamples, without multiplicity adjustment. Stars denote `*` P < 0.05, `**` P < 0.01 and `***` P < 0.001; raw P values and their resampling bounds are retained in the source data.

**(d)** Relative decreases in predicted reference RNA and AUPRC after regional dinucleotide shuffling, with target-gene exons protected, on 9,512 pairs including 387 positives. Promoters span 1 kb around the TSS; flanks extend 2 kb outside each feature. Bars average three reference shuffles; dots show individual shuffles. RNA decreases average pairwise linear percent changes; AUPRC decreases are percentages of native AUPRC (0.687). Each background is scored with ten focal-enhancer permutations.

**(e)** Enhancer/promoter choices and reporter architecture, followed by a miniature equal-compatibility reconstruction of measured MPRA expression. Orange, blue, and green blocks denote enhancer, promoter, and reporter-exon sequence. Teal cells and red profiles illustrate the MPRA and AlphaGenome readouts. The lower plot contains the same 5,592 203Ex78P pairs as Fig. S3d.

**(f-h)** AlphaGenome versus MPRA enhancer activity (**f**; 186 enhancer/library estimates), basal strength (**g**; 325 promoter/library estimates), and basal-residualized responsiveness (**h**; 325). For h, responsiveness is regressed on an intercept and each assay's own log2 basal strength separately within each library; plotted residuals retain their original units without standardization. Pearson r and Spearman rho are descriptive; dashed lines indicate equality.

**(i)** Equal-compatibility reconstruction of AlphaGenome MPRA expression on 5,592 pairs, duplicated in Fig. S3g. Model expression is Expr = P_basal * E_act, using linear basal strength and enhancer activity derived from the fixed log2-scale mean estimates. The exponent is one. Diagonal guides in e/i indicate equality. Colors identify the six selected promoter fragments in the key beneath i, which also applies to e. These are in-sample reconstructions; Pearson r and Spearman rho are descriptive.

**(j)** CTCF cassette architectures shared by k-n. Dark purple upward arrows mark the insertion positions. Bold 6 pt (5) labels identify the no-cassette baseline throughout the row.

**(k)** Digitized Car2 reporter measurements, AlphaGenome-predicted RNA and simulated expression proxy Q, normalized separately to the CE1-deleted, no-cassette control. The simulation uses capture probability 0.90, processivity 110 kb, activation threshold 10 kb, rosette weight 0.20 and 500 bp lattice spacing. Whiskers are 95% percentile bootstrap intervals across five trajectories.

**(l)** AlphaGenome CE2-TSS contact-enrichment fold changes and simulated unweighted bridged-time fold changes at Car2. AlphaGenome ratios exponentiate the condition-minus-control difference in mean log enrichment using mouse embryonic stem-cell Hi-C track 3. These measure distance-normalized enrichment; insertion-dependent distance expectations need not cancel. Simulation bars and intervals retain the same settings and seed bootstrap as k. Both Car2 axes are compressed sixfold above 1; their legend is shared. Observed measurements appear only in k.

**(m,n)** Mean RNA fold change **(m)** and contact log-enrichment change **(n)** for cassette insertions at ten K562 loci in native backgrounds, relative to matched no-cassette controls. P/E cassettes face inward; I is divergent. Error bars show SEM across loci. RNA tracks match the target strand and sum exons from transcripts whose annotated TSS lies within 500 bp of the nominated promoter (GENCODE v46); contact predictions use HCT116 as a proxy.
