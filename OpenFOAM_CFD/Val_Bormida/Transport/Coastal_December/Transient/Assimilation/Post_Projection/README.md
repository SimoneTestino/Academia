# Correcting a wind field before or after pressure projection

[Parent test](../) · [Frozen comparison](DESIGN.md) · [Results and controls](data/projection-proof.json)

A pressure projection changes the wind near an instrument. If the interpolation tries to match a local wind before that operation, the reconstructed field can lose part of the match. We measured the effect without inserting the current readings at Dego, Cadibona or Savona.

The pressure-aware calculation chooses amplitudes `w` by minimising

$$
\left\|\Sigma^{-1}(Gw-y)\right\|_2^2 + \frac{w^\mathsf{T}K w}{1.5^2}.
$$

Each column of `G` is the sampled response of a projected basis wind. The vector `y` contains innovations relative to the projected background. `K` is the original covariance kernel matrix and `Σ` contains fixed weights expressed as speed scales. They are regularisation settings. A separate set of 36 direct native projections tests the linear operator on the additional panel.

## What changes?

Every result below compares L with its pressure-aware counterpart. Both see other stations and local observations up to the preceding hour. The normalised speed error includes zero observations in the sums.

| Panel, each site | Dego | Cadibona | Savona | Total calms identified | False calm alarms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original 576 h | 26.31% → 25.69% | 18.18% → 17.39% | 15.02% → 14.62% | 1 → 0 of 27 | 8 → 5 |
| Additional 288 h | 18.22% → 17.61% | 12.07% → 11.52% | 11.92% → 11.93% | 0 → 1 of 2 | 4 → 2 |

The additional periods are all hours of 5–7 March, June, September and November 2026 UTC. They contain only two calms at these three instruments. They were set aside from the projection comparison, although the observation archive had already been analysed for other purposes.

Each location meets the aggregate 20% study target in the additional panel. Only 620 of those 864 individual hourly estimates fall within ±20%. The requirement to lower both speed and vector error at every site fails at Savona. At Mazzucca, an independent site in the initial comparison, the unshifted common-clock sample of 214 hours gives 41.9% → 42.0%. The register reports this subset separately from the available observations without the timing check.

These findings rule out the order of the correction alone as a sufficient remedy in this test. We retain the original carriers for transport. The study does not infer a concentration error from a wind error.

## Reproduction

Run after the [parent sequence](../), including the geographic replay. Keep the parent `stage` directory. The subdirectory name can change, its parent must still contain the original pressure responses. Use the same frozen `ICON` cache.

```bash
work="$stage/post"
mkdir -p "$work"
python scripts/periods.py "$project" "$ICON" "$work" "$NATIVE" --fit --get
python scripts/transfer.py "$project" "$ICON" "$work" "$NATIVE" --parent
python scripts/transfer.py "$project" "$ICON" "$work" "$NATIVE"
python scripts/score_transfer.py "$project" "$ICON" "$work" "$NATIVE"
```

The [retrieval log](data/profiles.json) and [time splits](data/prior.json) fix the inputs. Exact solver checksums refer to the original build. Use the direct velocity and continuity checks when comparing another platform.
