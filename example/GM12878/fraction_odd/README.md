# PCHi-C support for PctsNet predictions in GM12878

Select a preview to open the original PDF. The [GM12878 example](../../../README.md#gm12878) describes the matching procedure and the tables used to report enrichment and coverage.

The current odds ratio script counts each supported predicted pair once, correcting a duplicate count in an earlier script. Use `odds_by_distance.tsv` for the current estimates.

## Odds ratios by predicted interaction score

| [0 < r < 0.1](odd_PCHIC_1.pdf) | [0.1 ≤ r < 0.2](odd_PCHIC_2.pdf) | [r ≥ 0.2](odd_PCHIC_3.pdf) |
|---|---|---|
| [![Odds ratio, group 1](preview/odd_PCHIC_1.png)](odd_PCHIC_1.pdf) | [![Odds ratio, group 2](preview/odd_PCHIC_2.png)](odd_PCHIC_2.pdf) | [![Odds ratio, group 3](preview/odd_PCHIC_3.png)](odd_PCHIC_3.pdf) |

## Fraction of PCHi-C contacts recovered by experimental score

The supplied PDFs for the two highest score groups show identical curves. The group-specific counts and fractions are reported separately in `fraction_by_distance.tsv`.

| [Score ≤ 7](fraction_PCHIC_5.pdf) | [7 < score ≤ 10](fraction_PCHIC_8.pdf) |
|---|---|
| [![Coverage, group 1](preview/fraction_PCHIC_5.png)](fraction_PCHIC_5.pdf) | [![Coverage, group 2](preview/fraction_PCHIC_8.png)](fraction_PCHIC_8.pdf) |

| [10 < score ≤ 20](fraction_PCHIC_11.pdf) | [Score > 20](fraction_PCHIC_20.pdf) |
|---|---|
| [![Coverage, group 3](preview/fraction_PCHIC_11.png)](fraction_PCHIC_11.pdf) | [![Coverage, group 4](preview/fraction_PCHIC_20.png)](fraction_PCHIC_20.pdf) |
