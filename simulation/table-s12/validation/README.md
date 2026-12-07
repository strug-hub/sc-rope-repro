# Table S12 reproducibility checks

On 7 December 2026 the Table S12 script ran in a clean directory. It generated all 500 datasets from the recorded seeds, saved a checksum for each input and fitted JLN to each dataset. The completed results were then compared with the original fits.

The first run used a separate copy of the original R package library. The checksums of all 61 installed scRoPE files matched their original values. The run used R 4.5.2, scRoPE 0.4.1 and eight independent R processes with one numerical thread each. Fitting all 500 datasets took 344 seconds. Every input checksum and all 18 printed table cells matched. The maximum absolute discrepancy for any of the 1,000 coefficient records was under `5.0e-16` relative to the rounded original CSV. Comparing the original and regenerated R objects directly, all five numerical fields for both contrasts matched exactly in every dataset.

A second clean directory contained only the analysis source, reference files and a fresh R library of locked dependencies. scRoPE v0.4.1 was compiled and installed there from the source archive (SHA-256 `241cd051ca21909152ef593776b19cb60176b913946445f7085a4ccee5950d1d`). Four workers completed another 500 fits in 603 seconds. The newly compiled package reproduced every input, every archived numerical coefficient field and both columns of the printed table exactly. These local tests reused installed dependencies. Fetching the dependency set from the public registries was not part of the test.

The comparison also verified the size and SHA-256 checksum of all 2,022 files listed in the original archive. Its checksum list has SHA-256 digest `52363600216ee9af86253f0535d568c5f2d27534f6b4dd4124102b9268451783`.

[Verified installed build](verified-install.json) · [Fresh source build](source-build.json) · [Recomputed numerical table](table-s12-numeric.csv)
