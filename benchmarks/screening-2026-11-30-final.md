# Methane and hydrogen adsorption in 2,960 hypothetical imine COFs

The November 30 release adds pressure-dependent adsorption properties for 2,960 imine COFs to a collection of 24,760 unrelaxed periodic structures. All 17,760 independent simulations reached their registered endpoint. The journal and saved native files agreed on all six simulations per structure, with zero recorded failures. [Download the dataset and SHA-256 checksums](https://github.com/zzhenglab/COFdraw/releases/tag/screening-2026-11-30-final)

| Equimolar methane/hydrogen at 298 K | Completed runs | Models with resolved selectivity | Median selectivity among resolved models |
| --- | ---: | ---: | ---: |
| 1 bar | 8,880 | 2,960 of 2,960 | 5.25 |
| 30 bar | 8,880 | 2,960 of 2,960 | 4.17 |

## What the numbers mean

Each RASPA 3.1.0 grand canonical Monte Carlo run used a rigid, zero-charge framework, 10,000 initialization cycles and 25,000 production cycles. At each pressure, component loadings in mol/kg are means over three independent seeds. Both gas loadings have a between-seed sample standard deviation.

For the equimolar feed, selectivity is the adsorbed methane-to-hydrogen loading ratio. A seed qualifies when its hydrogen loading exceeds the native 95% block half-width. The dataset reports the mean of three seedwise ratios only if all three seeds qualify. Empty selectivity cells identify unresolved ratios. The 10-bar long reference for the same cohort remains sealed for independent prospective evaluation. [Force-field parameters and structural assumptions](../docs/raspa-methods.md)

## Files and provenance

The CIF ZIP contains the coordinate files, the complete candidate index in `results.csv`, method metadata, the pressure-specific table and the aggregation script. Join on candidate ID and exact CIF SHA-256. The companion `research-screen.json.gz` opens in **Explore COF chemical space → Simulation results**. Verify either download against `SHA256SUMS.txt`.

Across all families the release preserves 45,439 candidate outcomes, including 22,050 first-pass gas screens. The new calculations reuse the same CIFs. These are predictions for ideal, unrelaxed AA-stacked sheets. Earlier methane confirmations, temperature studies and force-field comparisons retain their own sampling protocols. [Earlier study methods](https://github.com/zzhenglab/COFdraw/blob/76cd83354ec6f70b7b22dee61754162ca863b2f4/benchmarks/screening-2026-11-26-paused.md) · [Final run census](pressure-2026-11-30.json)
