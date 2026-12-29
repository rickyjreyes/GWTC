"""Recreate numerical verdict from underlying artifacts, not historical prose.
No attempt to regenerate unverifiable external chronology or narrative fields.
"""
from independent import *
from scipy.stats import beta
import argparse
def numerical_verdict(primary, config):
    n=int(primary["null_n"]); ge=int(primary["exceedances"])
    if n<=0 or not 0<=ge<=n: raise ValueError("invalid Monte Carlo counts")
    p=(1+ge)/(1+n); T=primary["statistic_2loglr"]
    assert np.isclose(primary["p"],p,rtol=0,atol=1e-15)
    return {"statistic_2loglr":T,"exceedances":ge,"null_n":n,"seed":primary["seed"],"p":p,
            "exceed_rate_cp95":[float(beta.ppf(.025,ge,n-ge+1)) if ge else 0.,float(beta.ppf(.975,ge+1,n-ge)) if ge<n else 1.],
            "evaluator_verdict":"PASS_FUTURE_FROZEN_MODE" if T>0 and p<config["null"]["threshold"] else "FAIL_FUTURE_FROZEN_MODE"}
def main():
    conf=json.loads((V6/"frozen_inputs/protocols/future_gwtc_v1.json").read_text())
    primary=json.loads((V6/"results/future_result_GWTC-6.0.json").read_text())
    verdict=numerical_verdict(primary,conf)
    old=json.loads((V6/"results/VERDICT.json").read_text())["primary"]
    for k in verdict:
        if isinstance(verdict[k],(float,list)): np.testing.assert_allclose(verdict[k],old[k],rtol=1e-8,atol=1e-10)
        else: assert verdict[k]==old[k]
    train,y5,y6=mass_split()
    scores=[stat(x) for x in [train,y5,y6]]
    np.testing.assert_allclose(scores,[12.2972657468668,9.9501855796071,5.50192292843394],rtol=1e-12)
    with np.load(V6/"results/gwtc6_pe_chirp_mass_source.npz") as pe:
        pscores=[np.mean(2*(a*np.cos(K*np.log(pe[n]))+b*np.sin(K*np.log(pe[n]))-np.log(Z))) for n in pe.files]
    assert len(pscores)==67
    # exact semantic checksum verification of registered manifest
    manifest=ROOT/"validation/GWTC7/FROZEN_MANIFEST.json"
    digest=hashlib.sha256(manifest.read_bytes()).hexdigest()
    assert digest=="aced671f0e678243fd89f596cc5acdb83179ba801282182d8a9c7c44f5bf3b48"
    print(json.dumps({"reconstructed_numerical_verdict":verdict,"archived_numeric_fields_agree":True,
    "historical_narrative_generator":"not found in tracked tree or history; no claim of byte-for-byte generation",
    "point_estimate_scores":scores,"PE_expected_statistic":float(sum(pscores)),"PE_event_count":len(pscores),
    "GWTC7_manifest_sha256":digest},indent=2))
if __name__=="__main__": main()
