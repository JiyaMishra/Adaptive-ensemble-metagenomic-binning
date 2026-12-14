# Algorithm

```
harmonize(assignments)                       # validated table, NaN = unassigned
agreement  = agreement_table(df, tau)        # A(c), category, n_assigned
bio        = biological_consistency(df)      # B(c)
scores     = wA*A + wB*B + wV*V              # confidence in [0,1]
tiers      = assign_tiers(scores, thresholds)    # HIGH / MEDIUM / LOW
clusters   = consensus_clusters(df, tau)     # union-find over (tool, bin) nodes with J >= tau

S1: winner = cluster with most tool votes; ties -> tool order
S2: S1; LOW -> unassigned
S3: HIGH -> reliability-weighted vote (protected)
    others -> for each candidate cluster proposed by a tool:
                 score = 0.6*vote_share + 0.4*fit_to_HIGH_profile(cluster)
              accept best iff score >= 0.5 AND fit >= 0.3 AND margin over runner-up >= 0.05
              otherwise leave unassigned (reason recorded)

decision per contig: retained | reassigned | dropped | never_assigned   (+ reason code)
audit: counts per stage, then check_invariants()
```

Accounting identities enforced at every run:

* `N_input = N_assigned_by_any_tool + N_assigned_by_no_tool`
* `N_input = N_HIGH + N_MEDIUM + N_LOW`
* `N_input = Σ agreement categories`
* `N_input = retained + reassigned + dropped + never_assigned`
* `Σ selected_from_tool = final_assigned ≤ assigned_by_any_tool`
