## Fig. S2. Feature associations and sequence ablations

**(a)** Cliff's delta between model-positive and model-negative calls for AlphaGenome permutation (dark red) and ENCODE-rE2G*<sup>Extended</sup>* (dark green) at matched recall. The bottom bar for each feature compares 439 CRISPRi-positive links with 8,651 CRISPRi-negative links on the same cohort. Asterisks indicate between-model differences whose 95% gene-bootstrap intervals exclude zero, without multiplicity adjustment.

**(b)** Mean decreases in predicted reference RNA after regional ablation, comparing 387 CRISPRi-positive pairs (x axis) with 9,125 CRISPRi-negative pairs (y axis). Each labeled point is one of the five regions in Fig. 2d. Pairwise linear percent decreases are averaged over three reference shuffles, then across pairs within each class. Horizontal and vertical error bars show marginal 95% percentile intervals from 10,000 paired target-gene bootstrap resamples, using the same gene draws across classes and regions. Reference shuffles and predictions are held fixed. The dashed line indicates equal effects in both classes.

**(c)** Native versus regionally ablated enhancer-gene scores (top) and predicted RNA (bottom) for the 9,512 pairs in Fig. 2d. Each pair's edited prediction averages three reference shuffles; RNA is log-transformed before averaging. Target-gene exons are protected from reference shuffling.

**(d)** AUPRC differences after shuffling annotated features and rescoring the focal enhancer. Points show actual-mask minus translated-control AUPRC for four controls; black lines show means. The enhancer and full gene interval retain 1 kb flanks. Proximal regions extend inward and outward by up to 20 kb; short inward gaps are divided equally.

**(e)** Native versus feature-ablated enhancer-gene scores (left) and RNA (right), using the condition-specific nonempty-mask cohorts in d: 5,447-9,321 pairs, including 112-398 positives.

**(f)** Changes in AUPRC (top) and mean log<sub>2</sub> RNA (bottom) after internal randomization, relative to native sequence, on 9,514 pairs. Centered blocks, distributed 100 bp blocks, and single-base layouts use the indicated randomization methods. Shading shows 95% intervals from 1,000 paired target-gene bootstrap resamples.

**(g)** Native versus ablated enhancer-gene scores (left) and RNA (right) for the distributed-block conditions in f.

Scatterplots in c,e,g show CRISPRi positives; n gives their count (387 in c; 351 in g). Spearman rho and red borders use all eligible pairs. Dashed red lines indicate equality. RNA in c,e,g is the log<sub>2</sub>-transformed target-gene exon sum before focal-enhancer shuffling.
