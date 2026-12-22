# Yield Curve Analysis: Bond Risk Measures, Bootstrapping and Nelson-Siegel
![CI](https://github.com/alibrahimov/yield-curve-analysis/actions/workflows/ci.yml/badge.svg)

## Overview
Prices a fixed-coupon bond and computes its yield, duration, convexity and DV01, then bootstraps a spot curve from coupon bonds and fits a Nelson-Siegel curve to it.

## Method
1. **Bond measures:** price, yield to maturity (Newton's method), Macaulay and modified duration, convexity and DV01 for a 5-year, 5% semi-annual coupon bond at a 6% yield.
2. **Bootstrapping:** five annual-coupon bonds (1–5 years). Each spot rate is solved so that the bond's coupons, discounted at the earlier spot rates, plus its final payment reprice the bond exactly.
3. **Forward rates:** one-year forwards implied by consecutive spot rates.
4. **Nelson-Siegel:** fit level, slope, curvature and decay parameters to the spot curve with `scipy.optimize.curve_fit`.

## Results

![Yield curve](results/yield_curve.png)

5-year bond, 5% coupon, 6% yield: price 95.73, modified duration 4.34, convexity 22.3, DV01 0.042.

| Maturity | Spot rate | 1y forward | Nelson-Siegel fit |
| :---: | ---: | ---: | ---: |
| 1 | 4.04% | 4.57% | 4.04% |
| 2 | 4.30% | 5.42% | 4.31% |
| 3 | 4.68% | 6.42% | 4.67% |
| 4 | 5.11% | 7.61% | 5.11% |
| 5 | 5.60% | – | 5.60% |

The Nelson-Siegel fit is within 0.4 bp of the bootstrapped curve at every maturity.

## Tests
`test_yield_curve.py` checks that a bond prices at par when coupon equals yield, that the YTM solver recovers the input yield, that DV01 matches modified duration, and that the bootstrapped curve reprices every input bond.

## Limitations
The bond prices are illustrative, not market data.

## How to Run
```bash
git clone https://github.com/alibrahimov/yield-curve-analysis.git
cd yield-curve-analysis
pip install -r requirements.txt
python yield_curve_analysis.py
python -m pytest -q
```
