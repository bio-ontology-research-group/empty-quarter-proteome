# Final-review verification, 5 December 2026

The scientific source tested here is commit c83a6eb. Commit 4074a8c adds only the
compiled manuscript and supplement. The subsequent receipt commit adds this
verification record and refreshes the README description of the ten tests.

The Shaheen clean-clone job executes the included Slurm script, validates 30
input checksums, removes rebuildable outputs, and runs the full analysis target.
The output manifest covers 29 artifacts: eight PNGs (seven active and one
archived), 13 publication table bodies, two effect tables, the allele-power
table, two scalar-definition files, two batch tables and the catalogue counts.
PDF figure hashes contain creation metadata; reproducibility comparison uses
their PNG counterparts. The manuscript snapshot manifest separately pins the
exact reviewed PDF figures and sources.

`number_comparison.json` compares the 237 shared numerical definitions with the
reviewed baseline, 87b3c77. Seven additional definitions expose existing batch
retention and the independently verified structure-exclusion breakdown.
`pdf_validation.json` records the separately built clean-local-clone PDFs.

The earlier full rebuild, job 16436804, passed the analysis checks and matched
28 of 29 output hashes. Its figure-3 source and stored PNG preceded the final
line-break layout; the final source and complete rerun replace that delivery
gate. Its log is retained in the revision workspace.

Raw read mapping, upstream robust permutations, full simulation/resampling
collections, sequence searches and structure predictions are retained inputs;
this receipt does not claim their execution. All 13 author-action notes remain.

Final job 16436817 completed in 00:11:48 with exit status 0. All 29 output
fingerprints match, 220 numerical checks and 93 scalar references pass, and
all 10 regression tests and 18 supporting tests pass. The retained-claim
audit verifies 152 claims against 27 checksum-pinned sources.
