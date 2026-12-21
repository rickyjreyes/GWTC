# GWTC-7.0 independent data custody

Prepared 2026-12-20 for review before January 10, 2027.
**CONDITIONALLY READY.** The procedure is documented. No independent custodian
has agreed to serve, no future data have been acquired, and no evaluation has
taken place.

This document supplements [PROTOCOL.md](PROTOCOL.md). The registered protocol,
analysis code and manifest remain authoritative if any instruction conflicts.
Neither the January deadline nor this supplement changes the registered test.

## Registration and independence

| Registration item | Value |
|---|---|
| Original Git commit | [cbbb26c6695309109a1565c2bd1e8bc88826b190](https://github.com/rickyjreyes/GWTC/commit/cbbb26c6695309109a1565c2bd1e8bc88826b190) |
| Public PR | [#26](https://github.com/rickyjreyes/GWTC/pull/26), opened 2026-12-20 10:03:54 UTC |
| Merge record | [b3238ec7bd95afa8284ec9693112dddb666af000](https://github.com/rickyjreyes/GWTC/commit/b3238ec7bd95afa8284ec9693112dddb666af000), merged 2026-12-20 10:09:35 UTC |
| Manifest SHA-256 | `aced671f0e678243fd89f596cc5acdb83179ba801282182d8a9c7c44f5bf3b48` |

The manifest and all 21 listed files matched at the original commit and
the above main commit during preparation. The V4 parameters remain
k = 9.7, A = 0.38534801946867075, phase = 1.0982350914698238 rad;
a = 0.17539820818119706, b = 0.34311596388867205 and Z = 1.051624662201406.
The KDE bandwidth remains 0.19675997038948742.

The custodian may be any willing, technically competent person who is
independent of model fitting and analysis decisions and can verify GWOSC
publication and identity metadata. Institutional affiliation and paid
infrastructure are unnecessary. The operator and custodian should agree
in writing to the roles, publish or retain the agreement, and disclose
conflicts. A separate reviewer can reproduce the locked execution after
the primary outcome is publicly recorded. Each person attests only to
their own actions and records.

Use a public, independently controlled, timestamped repository or other
public archive for the receipt, roster and execution ledger. Keep exact
bytes and content hashes in at least two accessible copies where possible.
Git commits and SHA-256 establish byte identity relative to a known digest;
a commit's author date alone is not a trustworthy publication timestamp.
Preserve the hosting service's publication record (for example, a public
PR or release creation time), stable commit URL and receipt digest. A
custodian may additionally sign the receipt using their own verified key.

Self-administered public timestamping is useful evidence of chronology.
It does not establish independent custody or blindness. Document any
prior access or deviation truthfully; if independent review or release
provenance is absent, the registered independent-validation claim remains
blocked. Do not claim verified lack of access merely from a hash or log.

## Responsibilities

| Role | Responsibility |
|---|---|
| Custodian | Obtain the first complete official GWOSC GWTC-7.0 release, reconcile identities and completeness, archive unmodified sources, and publicly lock the receipt before handoff. See [CUSTODIAN_INSTRUCTIONS.md](CUSTODIAN_INSTRUCTIONS.md). |
| Analysis operator | Keep the frozen checkout and avoid future measurements until handoff. Verify receipt and manifest against independently published hashes, execute the single registered test and publish all outcomes. See [UNBLINDING_CHECKLIST.md](UNBLINDING_CHECKLIST.md). |
| Independent reviewer | Compare published timestamps to the release date, inspect the source/roster audit and all hashes, check signed attestations and reproduce from identical bytes after the primary outcome is public. |

The endpoint gate checks the supplied manifest digest, registered file
hashes, supplied receipt digest, receipt catalog, raw file hash,
sorted release names, historical names and selected GPS identities. It
does not verify HTTP provenance, release completeness against an external
roster, the custodian's identity, public timestamps or access history.
It also lacks a global execution lock. Exclusive local output creation
occurs after endpoint computation, so an external public execution
ledger and empty output directory are necessary.

## Scope of the result

The primary endpoint tests the registered detected-mass KDE null using
all newly eligible GWTC-7.0 events. The cumulative endpoint and robustness
checks are descriptive under the registered protocol. The independent
custody procedure cannot resolve the physical population-model or
measurement-response limitations. Report unavailable matching PE and
injection products as incomplete for the corresponding sensitivity
analysis, without altering or delaying a valid primary test.

Public verification requires the original registration, independently
published receipt and hashes, complete archived source data and roster,
identity audit, environment and command, original outputs and deviations.
Reviewers should compare N, T, p, discretization bounds, MC counts,
decision flags, the missing-mass list and all diagnostics using the same
registered code and identical inputs. A new reproduction is labeled as
such and never supersedes the primary outcome. No independent verification
or discovery is claimed until those steps actually take place.
