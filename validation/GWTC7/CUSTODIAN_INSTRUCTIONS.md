# Instructions for the independent custodian

Read [DATA_CUSTODY.md](DATA_CUSTODY.md) and the original
[PROTOCOL.md](PROTOCOL.md). This role starts before the data release.
The custodian must not score the data, inspect the modulation phase
contributions, or select events using the model. Until the handoff,
the operator should receive only readiness/status information.

## 1. Identify and archive the release

Wait for the first complete official GWOSC GWTC-7.0 release. Confirm the
catalog identifier, publication date, version and full roster against
the applicable LVK catalog paper and the [GWOSC official site](https://gwosc.org/).
An alert stream, partial data release or alternative catalog designation
does not satisfy the registered release rule. If nomenclature or the
available schema differs, record the discrepancy and block the primary
evaluation pending independent resolution under the existing protocol.
Do not silently translate the catalog or substitute a release.

On release, use an ordinary HTTPS client to download the complete GWOSC
allevents JSON (the [historically used API](https://gwosc.org/eventapi/json/allevents/))
into a private staging directory. The following is an example for future
use only. Do not run it until the release gate is met.

```bash
curl --fail --show-error --silent --location \
  --dump-header allevents.headers \
  --output allevents.json \
  --write-out '%{url_effective}\n' \
  https://gwosc.org/eventapi/json/allevents/ > allevents.url
date -u '+%Y-%m-%dT%H:%M:%SZ' > retrieval_utc.txt
sha256sum allevents.json
```

Record the official paper/release page URLs, official publication date
and time if available, effective source URL, retrieval UTC time, HTTP
response metadata and byte counts. Independently download the official
full roster and supporting catalog metadata. Save the original files
and their SHA-256 hashes (check source-published checksums when available).
Do not reserialize, edit, filter or deduplicate the API JSON. If it is
incomplete, do not transfer it for scoring. Record the failure and
retrieve the first complete release when available.

## 2. Reconcile the event roster before scoring

Compare every GWTC-7.0 `commonName` in the raw `events` dictionary
(`catalog.shortName == "GWTC-7.0"`) against the independently obtained
official roster, including previously published names and entries with
unavailable masses. Check the exact set and count, unique catalog names,
JSON event keys and source publication versions. Retain aliases,
superevent identifiers and GPS metadata in an identity audit. Do not
remove duplicate entries from the raw file to make the gate pass.

Use the registered
`validation/GWTC6_20261217/data/gwtc6_cumulative_clean.csv` and historical
raw archive listed in the manifest as the history reference. Review
the complete historical identities, all versions and official aliases.
Match new candidate names and timestamps, including possible aliases
within one second of each other or historical GPS times. The runner
checks this interval for newly selected events; independently review
the release's complete roster. Resolve ambiguous identity with official
evidence before locking. If unresolved, stop and disclose the issue.
Do not exclude an ambiguous event to proceed.

The archived builder marks a primary entry by catalog preference. Its
preference table predates GWTC-6.0 and GWTC-7.0, so those unknown ranks
can tie. Review version/primary assignment against the raw roster and
registered builder policy without scores. Competing versions that
change which entry is used for a new event, ambiguous primary assignment,
unexpected IDs, missing historical names, or unsupported schema are
blockers. Do not reorder raw entries, patch the builder, replace fields,
or silently rename entries. Previously seen events remain in the raw
archive and receipt; the registered runner excludes them from primary
scoring.

Publication eligibility is determined by the registered rules, including
primary commonName, p_astro >= 0.5, finite positive source-frame chirp
mass in solar masses and the original component fallback when chirp
mass is absent (null). Record unavailable masses for reporting. Do not
apply the later exploratory BBH-only or FAR boundary. The raw data and
receipt include the complete release even if fewer events qualify for
the primary test. Keep any mass-availability check independent of phase
or likelihood. Avoid distributing measurements to the operator before
handoff.

## 3. Lock and publish the receipt

Copy [CUSTODY_RECEIPT_TEMPLATE.json](CUSTODY_RECEIPT_TEMPLATE.json) to
`receipt.json` in staging. Fill all placeholders using the verified
release. In particular:

- `catalog` must equal `GWTC-7.0`.
- `official_names` must be a lexicographically sorted JSON list of all
  unique official GWTC-7.0 commonNames, including historical overlaps.
  Cross-check it against the independently retrieved roster, not solely
  a list generated from the raw API.
- `raw_sha256` is the digest of the exact archived API response.
- `manifest` is the externally pinned registered manifest digest.
- `source_url` and `retrieved_utc` record retrieval provenance.
- Fill the supplemental audit fields with the official sources, roster
  and audit hashes, custodian identity and honest attestations.

The template is deliberately unfilled. Do not submit it as evidence of
a completed custody. Only the first four fields above enter the runner's
receipt checks. The other fields and attestation are checked externally.

Run `sha256sum receipt.json` after final serialization. Publish the
exact receipt bytes and digest, roster, source inventory and signed or
attributable identity/completeness record under an independent
public timestamp before scoring or handing the data to the operator.
Keep the receipt digest outside the receipt itself. Archive the raw bytes
and make them available for post-result public reproduction.
A publicly readable Git repository with a PR or release timestamp
and a content-addressed commit URL is sufficient infrastructure.

After publication, transfer unmodified `allevents.json` and
`receipt.json`, plus the independently published receipt digest and
links to the provenance record. The operator must verify the received
bytes against that independently recorded digest and the raw hash
before execution. Retain your originals and log the UTC handoff.
Do not produce a revised receipt after scoring. Any subsequent official
correction is recorded separately and cannot replace the primary data.
