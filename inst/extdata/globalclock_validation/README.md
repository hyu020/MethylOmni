# GlobalClock numerical examples

Eight public-array profiles from GSE243529 are provided with the 167 probes required by the two GlobalClock models. The file contains beta values only; chronological ages are not supplied. These profiles are used for numerical comparison, not for estimating clinical associations.

Expected strict and training-median predictions were calculated with the original GlobalClock Python scoring function and the model definitions dated 2026-10-06. The R implementation is tested against those values with an absolute tolerance of 1e-8 years. Missing-probe examples are tested separately with defined masks.

Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243529

The masked examples retain the first four profiles, omit two low-weight GC12 probes in profile 5, one high-weight GC12 probe in profile 6, one low-weight GC160 probe in profile 7, and all GC160 probes in profile 8. These are defined missing-data examples derived from the public beta values.
