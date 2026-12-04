# Inference validation

## AlphaGenome and Cerberus

On December 2, 2026, the manuscript scoring routes at commit `197f597` were compared with the saved study outputs on an H200. The AG1 gradient check covered 777 K562 links. The permutation check covered 205 rows. The Cerberus pilot covered 64 links across five cell types, of which 60 were scored. Eligibility and track choices agreed. The maximum absolute difference was 0.0000042 for the AG1 normalized gradient and 0.00000095 for the AG1 mean permutation effect. Cerberus permutation scores agreed exactly, and normalized gradients differed by at most 0.00025.

For three constructs in each PPIF study, AG1 and Cerberus reproduced every reference and alternate member sum exactly. The user-defined cohort and edit-set routes passed CPU preparation and equivalence tests. GPU comparisons were performed on the manuscript routes only. The Borzoi and Enformer profile adapters have no recorded GPU comparison.

## AlphaGenome 2

On December 4, 2026, the hosted API was tested on 51 K562 gradient genes, 50 K562 permutation window groups, four teloHCASMC pairs across five arms, and three constructs per PPIF study. Request identities agreed with the study code. In the same-day comparison on repeated routes, all per-call values, permutation and gradient scores, profile arrays and member sums agreed exactly. The teloHCASMC permutation comparison was not repeated that day.

Across server dates, 11 of 50 K562 permutation scores changed sign. Use the deposited scores to reproduce the paper. A new API run measures the model served on the date of the request.
