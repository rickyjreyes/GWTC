# Reproducing the historical audit

Use a clean checkout of PR 31. All commands run from the repository root. Publication of the [supplement](CALIBRATION_PLAN.md) followed the original O4c diagnostics, so the entire extension is retrospective. It uses no future-event inputs. Never invoke a release evaluation during historical reproduction.

## Offline checks

Run the following with Python 3.12. The execution used NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, h5py 3.16.0, matplotlib 3.10.8, requests 2.34.2 and pytest 9.2.0. Hosted CI runs offline regression tests on Python 3.11. Tests check the committed receipts. External data acquisition and multi-gigabyte integration run separately.

```bash
H=research/hierarchy
sha256sum -c "$H/CALIBRATION_SHA256SUMS.txt"
python -m pytest -q
python validation/GWTC7/run.py reproduce > /tmp/gwtc-kde-replay.json
diff -u validation/GWTC7/REPRODUCTION.json /tmp/gwtc-kde-replay.json
python "$H/history_audit.py"
python "$H/kde_planning.py"
```

The KDE historical replay uses seeds 20261014, 20261220 and 20261221. KDE future sensitivity uses 20261220. The earlier true-injection and event robustness receipts use seeds 20261220 and 20261221 respectively. No matched PE catalog draws were made. Seed 20261220 in the supplementary protocol remains unused for that experiment. Minor platform differences in floating-point or graphics serialization may occur. Verify the checkout hashes before regenerating files.

## Rebuild the population diagnostics

Use an external data directory. Supply an existing verified O4 HDF if available. The original downloader reuses correct-length chunks and checks the final MD5. The campaign audit additionally checks SHA-256. The complete table is 4,377,727,880 bytes. The PE range reader fetches only historical sources identified in [provenance.json](provenance.json). It checks the original three decoded columns and records the priors and spins that were absent from the earlier compact extracts. The audit needs the extra fields and the O4b event integrals, which cannot be recovered from normalized grid weights. Keep the resulting per-event NPZ and JSON files to avoid repeated transfers. Rerun the same acquisition command after server throttling. Successful records are reused.

```bash
H=research/hierarchy
CACHE=/data/gwtc-historical
mkdir -p "$CACHE/pe" "$CACHE/selection"
python "$H/download.py" "$CACHE/obs.hdf"
python "$H/audit_pe.py" "$CACHE/pe" 4
python "$H/campaign_audit.py" "$CACHE/obs.hdf" "$CACHE/selection"
python "$H/population_audit.py" "$CACHE/pe" "$CACHE/selection"
python "$H/null_calibration.py"
python "$H/audit_figures.py"
python -m pytest -q
```

Do not overwrite training.json or run a new freeze. The original O4b posterior, all three exponential test scores, individual test increments and single-deletion scores are checked before the derived tables are saved. The alternative injection-spin diagnostic integrates a separate O4b posterior on the same grid and never replaces the lock.

## Audit trail

- [Official sources and inputs](provenance.json) include the three PE release indexes, individual URLs, expected whole-file MD5s, decoded column hashes and injection metadata. The two O4b release indexes must match the original byte hashes. O4c uses the archived index. HDF5 analytic prior strings are indexed by the exact selected label. The SHA-256 for the selected prior is computed on the parsed dictionary serialized with Python JSON sorted keys. The spin digest concatenates little-endian float64 arrays in a₁, a₂, tilt₁, tilt₂ order. The downloaded PE files were range-read, so their full MD5s remain unchecked.
- [Campaign receipt](campaign.json) records the full SHA-256 and hashes of the derived NPY arrays by window. Columns of the 6 × n arrays correspond to injections. Rows are GPS, source primary mass, q, z, proposal correction and isotropic-spin ratio. The additional FAR-qualified rows without a published qualifying probability are used only for sensitivity bounds. The search schema and observation windows come from [LVK record 22286580](https://zenodo.org/records/22286580) and its archived documentation checksum.
- [Grid integrals](grid_integrals.csv) record sums of event log factors after selection and the separate log selection sums. They suffice to recover marginal evidence differences, nuisance probabilities and the cumulative identity offline. Absolute values omit constants common to the compared models. [Historical ledger](historical_ledger.csv) supplies independent aggregate checks and deletion diagnostics. Bootstrap outcomes from the original audit are in [sensitivity.csv](sensitivity.csv).
- [Null gates](null_gates.json) record the actual missing conditions. The batch scorer requires positive posterior integrals for 67 measured events at every grid point and both hypotheses. A raw injection table cannot be supplied as a catalog. The exact-count helper is for independent, unweighted trials only. No detector-response emulator is supplied or certified.
