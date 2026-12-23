# Carrier contributions and sensitivity to site selection

The inputs are derived observations for Supplementary Figure S6b and Supplementary Note S5. Each row of site-differences.tsv gives the mean shallow subsurface read share minus the mean root-adjacent read share in percentage points at one site, after matching visits and laboratory batches. Positive differences favour the shallow subsurface.

D and C denote all carriers of the ranked DUF1529 and ChrB C-terminal families. L denotes carriers of both families with the DUF1529 gene followed within four positions on the same strand by the ChrB gene. Other denotes the remaining carriers of both families. Donly and Conly denote carriers of just one ranked family. The sums L + other + Donly and L + other + Conly recover D and C. The margins subtract half the respective total from L. These are signed differences and can cancel.

Run the following commands with Python 3, pandas, NumPy, SciPy and Matplotlib from this directory.

    python3 replay.py
    python3 plot.py
    python3 spatial.py

The plot script checks both sums and regenerates carrier-means.tsv and Supplementary Figure S6 (including the filtered contributions in filtered.tsv) using 10,000 resamples of the 41 sites. The spatial script orders those sites by transect distance in site-positions.tsv and regenerates sites.tsv and windows.tsv. Each row of windows.tsv identifies the ten omitted sites and gives means over the remaining 31. Both means must be positive, the first margin positive and the second negative for the joint comparison to hold.

The two rows of campaign.tsv are extracted from the campaign analysis of the ranked families. Odd denotes campaigns 1, 3 and 5, even denotes 2 and 4. The three adjusted probabilities per group are sq, tq and rq for the within-family, tree and permutation tests. The replicated column indicates agreement of direction and passage of all three criteria in both groups. The campaigns share a genome catalogue and sampling sites.

Run python3 replay.py first with pandas, SciPy and NumPy. It starts with the original library-level carrier abundances and denominators, genome traits, family assignments, ordered-pair calls, and matched first-read counts. It checks the paired contrasts against the site file and the adjusted test statistics against the priority list. It generates dna-summary.tsv and ordered-species.tsv and reports the regression and RNA sensitivity results. The source subset contains the matched gene rows of Supplementary Data 5 with their original indices. The inputs are derived from mapping, clustering and annotation and do not include raw reads.

Run python3 sensitivity.py before plot.py. It refits regional slopes, checks SulP neighbour prediction and creates paired.tsv for Supplementary Figure S6a. The inputs include all 387 flagged columns in flagged.tsv.gz and transporter calls in sulp.tsv. Supplementary Figure S6a reports site medians of log2 ratios within shared laboratory batches, excluding all flagged contributions from carrier and mapped totals. In paired.tsv share uses all reads, mapped divides by the remaining community total and scaled multiplies the share of all reads by extract DNA. The denominator column of carrier-input.tsv.gz sums the CoverM fractions for all catalogue genomes except the contaminant. Supplementary Figure S6b uses this denominator for the full catalogue and subtracts flagged reads in the reduced catalogue. adjusted.tsv gives the latter estimates and sensitivity to omitting libraries with over half of mapped reads flagged. filtered.tsv separately holds the denominator constant. The two panels differ in sample eligibility and in the summaries of paired observations.

The plot script creates the revision directory beside source-data and writes carrier-means.pdf there.
