# GWTC-7.0 unblinding checklist

Use this checklist only when the registered release is available.
[PROTOCOL.md](PROTOCOL.md) governs every analysis decision.
Current status is conditional on an independent custodian and successful
release and provenance checks. This supplement does not authorize
interim looks or additional tests.

## Before handoff

- [ ] Confirm the independent custodian has agreed and disclosed conflicts.
      Record the operator's and custodian's prior-access attestations.
- [ ] Confirm the first complete official GWOSC GWTC-7.0 release and
      verify the registered commit predates it using the external record
      in [DATA_CUSTODY.md](DATA_CUSTODY.md).
- [ ] Verify the custodian's public receipt, SHA-256 digest, original data
      hash, full roster, source provenance and alias/completeness audit.
      Receipt publication must precede scoring and handoff.
- [ ] Pin the registered checkout. Use a clean detached checkout of
      `cbbb26c6695309109a1565c2bd1e8bc88826b190`. Save the manifest digest
      from its public registration record and verify all 21 hashes.
      Do not run a freeze, historical reproduction or calibration to
      complete preflight.

Example checkout and standard-library hash check (from a machine with
Git and Python 3; use a new destination):

```bash
git clone https://github.com/rickyjreyes/GWTC.git GWTC-registered
cd GWTC-registered
git checkout --detach cbbb26c6695309109a1565c2bd1e8bc88826b190
git status --short
python - <<'PY'
import hashlib, json
from pathlib import Path

pin = "aced671f0e678243fd89f596cc5acdb83179ba801282182d8a9c7c44f5bf3b48"
raw = Path("validation/GWTC7/FROZEN_MANIFEST.json").read_bytes()
if hashlib.sha256(raw).hexdigest() != pin:
    raise SystemExit("Wrong manifest")
files = json.loads(raw)["sha256"]
if len(files) != 21:
    raise SystemExit("Wrong file count")
for path, digest in files.items():
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != digest:
        raise SystemExit("Changed file: " + path)
    print("OK", path)
print("21/21 frozen files verified")
PY
```

Use a fresh environment outside the checkout, install the registered
`requirements.txt`, and record Python, platform, package versions and
checkout SHA. The registered dependency file sets version minima;
archive the actually resolved environment (e.g. `python -m pip freeze`)
for reproduction. Do this without future data or running a scientific
test. Keep the checkout unchanged.

## At handoff

- [ ] Receive exactly the locked raw file and receipt. Verify both digests
      with `sha256sum` against the custodian's independently published
      values. No preliminary scores or inspection of mass residuals.
- [ ] Record the handoff and confirm all checks passed. Resolve preflight
      problems before starting the registered program. If release or
      provenance is blocked, publish that status.
- [ ] Publish a dated execution-intent entry referring to the registered
      commit, both receipt/raw hashes, and one designated primary
      operator. Check the shared audit record for any earlier attempt.
      Record the command and environment in a separate audit folder.
      No competing primary runners or optional stopping.

## Single registered execution

From an empty output directory outside the checkout, after all gates
are satisfied, run exactly the command from the original protocol.
Replace `/absolute/path/GWTC-registered`, the two input paths and
`RECEIPT_SHA` with real values. Logs can be saved in the empty directory
by shell redirection. The manifest pin is literal.

```bash
python /absolute/path/GWTC-registered/validation/GWTC7/run.py release \
  aced671f0e678243fd89f596cc5acdb83179ba801282182d8a9c7c44f5bf3b48 \
  /absolute/path/allevents.json /absolute/path/receipt.json RECEIPT_SHA \
  > primary.stdout.log 2> primary.stderr.log
exit_status=$?
printf '%s\n' "$exit_status" > primary.exit_status
date -u '+%Y-%m-%dT%H:%M:%SZ' > primary.finished_utc
```

Record the start UTC immediately before launch. Preserve the exact
`GWTC7-endpoints.json` and `GWTC7-diagnostics.json` if created, the command,
environment, timestamps, exit status and all logs and hashes. Record
any absent or partial file as a failure artifact. The primary is the
GWTC-7-only upper-tail test at alpha 0.05 with T > 0 and the registered
rounding/guard checks. Report unresolved bounds as inconclusive. The
nested 5-sigma flag uses the registered 2.866515718791933e-7 threshold
and requires independent reproduction. Report the retrospective pooled
endpoint with its selection limitation, and all diagnostics. Do not
combine their p-values or interpret the result as proof of WCT.

## Failure and reproduction

- Before invocation, correct operational problems (permissions,
  dependencies, path or transfer errors) using the original locked
  bytes. Record them. Never change registered code or data.
- Once invoked, record that attempt publicly and preserve all
  outputs and partial files. Exit failure or absent output may occur
  after scoring. Exclusive local creation does not prove that no
  score was computed. Do not retry a primary run in another directory
  or delete partial files. Publish the failure/deviation. An independent
  reviewer may reproduce from identical bytes, with the attempt history
  preserved and results labeled reproduction, never a replacement
  primary. Do not rerun endpoints to recover missing diagnostics.
- Publish the primary outcome and all negative, inconclusive and
  positive results and deviations regardless of significance. Add a
  timestamped ledger entry and downloadable immutable-by-hash
  archive of the evidence. Do not replace output with later corrections.
- Independently verify the hashes and registry chronology, then
  reproduce using identical input bytes, registered commit and recorded
  environment in a separate labeled reproduction directory.
- Keep the optional registered physical sensitivity analysis separate.
  If official matched PE/injections and independently validated weights
  are available, follow the original protocol's PE archive requirements
  and its separate `run.py physical MANIFEST_SHA GWTC7-endpoints.json samples.npz PE_SHA`
  invocation. Otherwise mark it incomplete. No retrospective or BBH-only
  analysis replaces the primary.

The final public record should include the complete receipt and hash,
official data and roster hashes and retrievable archives, source/alias
audit, manifest and checkout identifier, all execution records, original
outputs, prior-access attestations and reviewer status. A reviewer must
be able to distinguish what was independently verified from self-report.
