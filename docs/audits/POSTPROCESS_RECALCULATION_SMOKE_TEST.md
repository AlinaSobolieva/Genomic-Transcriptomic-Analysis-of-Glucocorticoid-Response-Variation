# B/C postprocessing smoke test — verified in packaging session

**Run type:** offline rerun of the final Python synthesis script against archived **processed recount3 DESeq2 output tables**; not a new read alignment, not a DESeq2 refit, and not a reproduction of raw GDU/EUR genomic inputs.

Command used from the packaged source:

```bash
DIPLOMA_ROOT=/path/to/test_root OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python scripts/part_c/final/04_recalculate_practical_synthesis.py
```

The test root had `data/` pointing to the packaged `data/` and a clean output `results/` directory. **Exit status: 0**. All **12 final B/C tabular outputs** were regenerated.

- Eight `.tsv` files matched the frozen published versions **byte for byte**.
- Four `.tsv.gz` files matched the published versions **byte for byte after decompression**. Different compressed bytes are expected because gzip headers can contain different timestamps.
- The two expression-matched Monte Carlo outcomes were reproduced with exactly the same published numerical values using 20,000 draws and seed `20261106`.
- This test cannot establish raw-data sequencing quantification or R/Bioconductor version reproducibility; these require separate external dependencies.
