# Original referee critique supplied by Richard J. Reyes

Verbatim comment as supplied for this audit (not independently tied to a Reddit URL or account). Kept separately from the scientific assessment.

> This post of your just appeared in my feed, but in temporal order. No wonder nobody responded. Reddit is very good at what it should be doing. It is also quite annoying to linked to an earlier version of the document.
>
> We consequently preregister the prospective prediction
> k_pred = 9.7   (12)
> with the primary frequency interval
> 9.5 ≤ k ≤ 10.0   (13)
>
> Throughout you present numbers to about 8 decimal places, and here to 1 decimal place. Can you explain:
>
> •	⁠what happened to the sig figs?
> •	⁠why the sig figs?
> •	⁠where dpes the k_pred (12) come from?
> •	⁠where does the range (13) come from?
> •	⁠where are the parameter-space contour plots?
>
> You also mentioned:
>
> The initial exploratory analysis identified significant log-domain residual structure but was sensitive to histogram binning, baseline specification, and coordinate choice. We therefore constructed a strict train/holdout protocol in which model-selection decisions were made using training data only and the resulting mode was frozen before evaluation of GWTC-5 events.
>
> Where is the analysis showing the problem with the binning, showing that the new "protocol" does not have this problem, and demonstrating the robustness of the current results to binning (and more besides)?
>
> To be frank, this paper is very unclear or otherwise poorly constructed, and contains several notable issues. The paper fails to notify the reader what what the proposed model actually is (including any justification for why a given model is used, and how it compares to any other model) or what the V2, V3, and so on are; fails to explain what statistical tools or analysis are being employed; fails to explore the data with the reader (although there is a S12.2 Selection effects section, that is wholly incomplete); fails to employ or even understand proper error analysis; and, generally, fails to justify anything claimed. There are all sorts of weird inconsistencies that make the reader very much question the veracity of what is presented - for examples, Fig 2 (p7) does not look like it was generated from several hundred data points; Fig 3 (p10) indicates that the error range around k_pred is not symmetrical and yet this is not explored in the text (nor does the text explore the difference between the dashed line and "V3 training maximum", whatever that is. And, again, the binning is very weird, particularly given equal spaced they appear to be in the log-space employed); Not a single figure is referenced in the text.
>
> Sections S15.1 and 15.2 are in crackpot territory - what scientific benefit do those hashes present to the reader? None. You appear to be more interested in protecting any intellectual property than doing actual science.
>
> S17 Falsification Criteria is poorly constructed, and contains a list of unjustified claims concerning how the model would "fail". None of those listed criteria would count as falsification. Point 3 is particularly weird (and I forgot to focus on it early in this reply):
>
> 3. the feature appears with comparable strength under arbitrary coordinate transformations
>
> Why is this not part of the data analysis and statistical analysis? And, more the point, what are you talking about? In S5.1 Log-domain density field (p5) you write:
>
> For each positive chirp mass, define the log-mass coordinate
> ℓ_i = ln M_chirp,i        (31)
>
> What "arbitrary coordinate transformations" are you referring to? You appear to be fitting some model of some sort to the log-space of the mass, something that should be clearly defined as part of your model. Are you claiming that your model might produce different results if it were constructed differently? Because, of course it would, as would any model. Of course, you never present your model, so who actually knows? Not the reader.
>
> Lastly, who wrote the python code? The command line arguments are very nice. LLM-generated, by chance?
>
> Please explain, for example, the following (gwtc4_wct_catalog_scan_compound_posterior.py):
>
> ```python
> for i in range(null_n):
>         y_null = baseline + resid0[rng.permutation(len(resid0))]
>         _, best, _, _ = harmonic_scan(x, y_null, w, k_grid, degree)
>         null_max[i] = best["delta_chi2"]
>         if (i + 1) % 500 == 0 or i + 1 == null_n:
>             print(f"[null] {i+1}/{null_n}")
> ```
>
> I'm particularly interesting in the divisibility by 500 of the index. Point to where this is explained in the text.
>
> While I have your attention, what produced VERDICT.json?

See [criticism-resolution matrix](REFEREE_MATRIX.md) and [draft response](RESPONSE_DRAFT.md).
