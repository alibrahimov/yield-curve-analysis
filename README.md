# Yield Curve Analysis: Treasury Spot Curve and Rate Risk
![CI](https://github.com/alibrahimov/yield-curve-analysis/actions/workflows/ci.yml/badge.svg)

## Overview
Builds a US Treasury spot curve from official par yields, checks it against the zero-coupon curve published by the Federal Reserve for the same day, fits Nelson-Siegel and Svensson curves, and measures how much a small Treasury portfolio lost when yields rose in 2026.

## Data
- [Daily par yields](https://home.treasury.gov/resource-center/data-chart-center/interest-rates/TextView?type=daily_treasury_yield_curve&field_tdr_date_value=2026) from the US Treasury, for 2 January and 18, 21 and 22 December 2026 (`data/treasury_par_yields_2026.csv`, same layout as the official CSV).
- [Zero-coupon curve](https://www.federalreserve.gov/data/nominal-yield-curve.htm) from the Federal Reserve for 18 December 2026 (Gürkaynak, Sack and Wright), used only as a check.

## Method
1. **Par curve:** the published maturities from 6 months to 30 years are interpolated to every half-year with PCHIP.
2. **Bootstrapping:** discount factors are solved one half-year at a time so that every par bond is worth exactly 100. They give spot and one-year forward rates (continuously compounded).
3. **Curve fits:** Nelson-Siegel and Svensson. The decay parameters come from a grid search and the betas from a linear regression.
4. **Rate risk:** $10m each of 2, 5, 10 and 30-year par bonds bought on 2 January 2026, repriced after a +100 bp parallel shift and after the move that actually happened by 18 December. The full repricing is compared with the duration and convexity estimate.

## Results

![Yield curve](results/yield_curve.png)

US Treasury curve on 18 December 2026:

| Maturity | Par yield | Spot rate | 1y forward | Nelson-Siegel | Svensson | Fed zero curve | Spot − Fed |
| :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 4.74% | 4.69% | 4.82% | 4.69% | 4.67% | 4.71% | −2.4 bp |
| 2 | 4.81% | 4.76% | 4.78% | 4.67% | 4.75% | 4.72% | +4.0 bp |
| 5 | 4.82% | 4.76% | 4.91% | 4.76% | 4.76% | 4.79% | −2.7 bp |
| 10 | 4.98% | 4.95% | 5.51% | 5.04% | 4.96% | 5.02% | −7.2 bp |
| 20 | 5.41% | 5.52% | 5.34% | 5.39% | 5.49% | 5.43% | +8.3 bp |
| 30 | 5.37% | 5.37% | – | 5.54% | 5.32% | 5.55% | −17.8 bp |

- The bootstrapped spot rates are on average 6.2 bp away from the Fed curve. The Treasury curve is built from the most recently auctioned securities and the Fed curve leaves those out, so a gap of a few basis points is expected.
- Nelson-Siegel misses the hump at 20 years (fit error 8.5 bp). The extra Svensson term brings the error down to 2.3 bp.

Loss on the portfolio ($40m face value), with coupons set at the 2 January par yields:

| Bond | Modified duration | DV01 | +100 bp shift | Yield change in 2026 | Loss, full repricing | Duration only | Duration + convexity |
| :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2Y | 1.92 | $1,916 | −$193k | +134 bp | −$253k | −$257k | −$253k |
| 5Y | 4.52 | $4,522 | −$450k | +108 bp | −$475k | −$488k | −$475k |
| 10Y | 8.10 | $8,101 | −$788k | +79 bp | −$619k | −$640k | −$616k |
| 30Y | 15.70 | $15,704 | −$1,399k | +51 bp | −$760k | −$801k | −$754k |
| **Total** | | **$30,243** | **−$2,829k** | | **−$2,107k (−5.3%)** | **−$2,186k** | **−$2,097k** |

Short yields rose much more than long yields, so a parallel shift is a poor description of 2026. The 30-year bond still caused the largest loss because of its duration. Duration alone overstates the loss by 3.8%; with convexity the error is 0.5%.

## Tests
`test_yield_curve.py` checks that the bootstrapped curve reprices every par bond, that the published yields survive the interpolation, that a flat curve gives flat spot and forward rates, that the fit recovers a known Nelson-Siegel curve, and that duration, convexity and DV01 agree with full repricing.

## Limitations
- The rate risk part is an instant move: coupon income and the bonds getting shorter during the year are left out.
- PCHIP is one choice among several. With linear interpolation the average gap to the Fed curve is 5.8 bp instead of 6.2 bp.
- To use another day, add its row from the Treasury CSV to `data/` and change `DATE`.

## How to Run
```bash
git clone https://github.com/alibrahimov/yield-curve-analysis.git
cd yield-curve-analysis
pip install -r requirements.txt
python yield_curve_analysis.py
python -m pytest -q
```
