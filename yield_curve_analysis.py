import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator
from scipy.optimize import newton

PAR_YIELDS = "data/treasury_par_yields_2026.csv"            # US Treasury, official daily par yields
FED_ZERO_CURVE = "data/fed_zero_coupon_2026-12-18.csv"      # Federal Reserve zero-coupon curve, same day
DATE = "2026-12-18"
START_DATE = "2026-01-02"                                   # start of the year, used for the rate risk scenario
COLUMNS = {"6 Mo": 0.5, "1 Yr": 1, "2 Yr": 2, "3 Yr": 3, "5 Yr": 5, "7 Yr": 7, "10 Yr": 10, "20 Yr": 20, "30 Yr": 30}
GRID = np.arange(1, 61) / 2                                 # every half-year up to 30 years
PORTFOLIO = [2, 5, 10, 30]                                  # maturities held, equal face value
FACE = 10_000_000


# ---------- Single bond measures ----------

def cash_flows(face, coupon_rate, maturity, freq=2):
    flows = np.full(int(maturity * freq), face * coupon_rate / freq)
    flows[-1] += face
    return flows


def bond_price(face, coupon_rate, ytm, maturity, freq=2):
    flows = cash_flows(face, coupon_rate, maturity, freq)
    return np.sum(flows / (1 + ytm / freq) ** np.arange(1, len(flows) + 1))


def yield_to_maturity(price, face, coupon_rate, maturity, freq=2):
    return newton(lambda y: bond_price(face, coupon_rate, y, maturity, freq) - price, 0.05)


def macaulay_duration(face, coupon_rate, ytm, maturity, freq=2):
    flows = cash_flows(face, coupon_rate, maturity, freq)
    periods = np.arange(1, len(flows) + 1)
    pv = flows / (1 + ytm / freq) ** periods
    return np.sum(periods * pv) / np.sum(pv) / freq


def modified_duration(face, coupon_rate, ytm, maturity, freq=2):
    return macaulay_duration(face, coupon_rate, ytm, maturity, freq) / (1 + ytm / freq)


def convexity(face, coupon_rate, ytm, maturity, freq=2):
    flows = cash_flows(face, coupon_rate, maturity, freq)
    periods = np.arange(1, len(flows) + 1)
    pv = flows / (1 + ytm / freq) ** periods
    return np.sum(pv * periods * (periods + 1)) / ((1 + ytm / freq) ** 2 * np.sum(pv)) / freq ** 2


def dv01(face, coupon_rate, ytm, maturity, freq=2):
    up = bond_price(face, coupon_rate, ytm + 0.0001, maturity, freq)
    down = bond_price(face, coupon_rate, ytm - 0.0001, maturity, freq)
    return (down - up) / 2


# ---------- Curve ----------

def load_par_yields(path, date):
    """Par yields for one day as decimals, indexed by maturity in years."""
    table = pd.read_csv(path)
    table["Date"] = pd.to_datetime(table["Date"], format="%m/%d/%Y")
    row = table.set_index("Date").loc[pd.Timestamp(date)]
    return pd.Series({years: row[name] / 100 for name, years in COLUMNS.items()})


def interpolate_par_curve(par):
    """Par yield at every half-year. PCHIP keeps the shape between the published maturities."""
    return PchipInterpolator(par.index.values, par.values)(GRID)


def bootstrap(par_grid):
    """Discount factors from par yields. A par bond with semi-annual coupon c is worth 100, so
    1 = c/2 * (sum of earlier discount factors + D) + D, which is solved for D one half-year at a time."""
    discount = np.zeros(len(par_grid))
    for i, c in enumerate(par_grid):
        discount[i] = (1 - c / 2 * discount[:i].sum()) / (1 + c / 2)
    return discount


def spot_rates(discount):
    """Continuously compounded zero-coupon rates."""
    return -np.log(discount) / GRID[:len(discount)]


def forward_rate(discount, start, end):
    """Continuously compounded rate locked in today for the period between two maturities (in years)."""
    return np.log(discount[int(2 * start) - 1] / discount[int(2 * end) - 1]) / (end - start)


def loadings(t, taus):
    """Nelson-Siegel loadings (level, slope, curvature); a second tau adds the Svensson term."""
    columns = [np.ones_like(t)]
    for i, tau in enumerate(taus):
        slope = (1 - np.exp(-t / tau)) / (t / tau)
        if i == 0:
            columns.append(slope)
        columns.append(slope - np.exp(-t / tau))
    return np.column_stack(columns)


def fit_curve(t, rates, svensson=False):
    """Grid search over the decay parameters; for each one the betas are a linear regression."""
    first = np.arange(0.5, 10.01, 0.25)
    second = np.arange(2, 25.01, 0.5)
    candidates = [(a, b) for a in first for b in second if b >= 1.5 * a] if svensson else [(a,) for a in first]
    best = None
    for taus in candidates:
        X = loadings(t, taus)
        betas = np.linalg.lstsq(X, rates, rcond=None)[0]
        rmse = np.sqrt(np.mean((X @ betas - rates) ** 2))
        if best is None or rmse < best["rmse"]:
            best = {"taus": taus, "betas": betas, "rmse": rmse, "fitted": X @ betas}
    return best


# ---------- Rate risk ----------

def price_on_curve(face, coupon_rate, maturity, discount):
    flows = cash_flows(face, coupon_rate, maturity)
    return np.sum(flows * discount[:len(flows)])


def rate_risk(par_start, discount_start, par_end, discount_end, shift=0.01):
    """Reprices par bonds issued at the start date after (1) a parallel shift of the spot curve and
    (2) the move that actually happened, and compares (2) with the duration + convexity estimate."""
    shifted = discount_start * np.exp(-shift * GRID)
    rows = []
    for m in PORTFOLIO:
        coupon = par_start[m]
        dy = par_end[m] - par_start[m]
        md, cx = modified_duration(FACE, coupon, coupon, m), convexity(FACE, coupon, coupon, m)
        rows.append({
            "Maturity": f"{m}Y",
            "Coupon": coupon,
            "Modified duration": md,
            "Convexity": cx,
            "DV01": dv01(FACE, coupon, coupon, m),
            "P&L +100 bp": price_on_curve(FACE, coupon, m, shifted) - FACE,
            "Yield change (bp)": dy * 1e4,
            "P&L actual move": price_on_curve(FACE, coupon, m, discount_end) - FACE,
            "Duration only": -md * dy * FACE,
            "Duration + convexity": (-md * dy + 0.5 * cx * dy ** 2) * FACE,
        })
    table = pd.DataFrame(rows).set_index("Maturity")
    total = table.sum()
    total[["Coupon", "Modified duration", "Convexity", "Yield change (bp)"]] = np.nan
    table.loc["Total"] = total
    return table


def main() -> None:
    os.makedirs("results", exist_ok=True)

    par, par_start = load_par_yields(PAR_YIELDS, DATE), load_par_yields(PAR_YIELDS, START_DATE)
    discount, discount_start = bootstrap(interpolate_par_curve(par)), bootstrap(interpolate_par_curve(par_start))
    spot, spot_start = spot_rates(discount), spot_rates(discount_start)

    ns, sv = fit_curve(GRID, spot), fit_curve(GRID, spot, svensson=True)
    fed = pd.read_csv(FED_ZERO_CURVE).set_index("maturity")["zero_yield"] / 100
    gap = (pd.Series(spot, index=GRID).loc[fed.index] - fed) * 1e4

    years = [1, 2, 3, 5, 7, 10, 20, 30]
    at = [int(2 * y) - 1 for y in years]
    curve = pd.DataFrame({
        "Par yield": par.loc[years].values,
        "Spot rate": spot[at],
        "1y forward": [forward_rate(discount, y, y + 1) if y < 30 else np.nan for y in years],
        "Nelson-Siegel": ns["fitted"][at],
        "Svensson": sv["fitted"][at],
        "Fed zero curve": fed.loc[years].values,
        "Spot - Fed (bp)": gap.loc[years].values,
    }, index=pd.Index(years, name="Maturity"))
    risk = rate_risk(par_start, discount_start, par, discount)

    print(f"US Treasury curve, {DATE}\n")
    print((curve * [100, 100, 100, 100, 100, 100, 1]).round(2).to_string())
    print(f"\nFit error (RMSE): Nelson-Siegel {ns['rmse'] * 1e4:.1f} bp, Svensson {sv['rmse'] * 1e4:.1f} bp")
    print(f"Decay parameters: Nelson-Siegel {ns['taus'][0]:.2f}, Svensson {sv['taus'][0]:.2f} and {sv['taus'][1]:.2f}")
    print(f"Bootstrapped spot rates vs Fed curve, 1-30 years: mean gap {gap.abs().mean():.1f} bp, max {gap.abs().max():.1f} bp")
    print(f"\nRate risk of 4 x ${FACE:,} par bonds bought on {START_DATE}\n")
    print(risk.round(4).to_string())
    curve.round(6).to_csv("results/curve.csv")
    risk.round(4).to_csv("results/rate_risk.csv")

    plt.figure(figsize=(9, 5.5))
    plt.plot(GRID, spot * 100, label=f"Spot curve, {DATE}")
    plt.plot(GRID, sv["fitted"] * 100, "--", label="Svensson fit")
    plt.plot(GRID, ns["fitted"] * 100, ":", label="Nelson-Siegel fit")
    plt.scatter(fed.index, fed * 100, s=14, color="black", zorder=3, label="Fed zero-coupon curve")
    plt.plot(GRID, spot_start * 100, color="grey", label=f"Spot curve, {START_DATE}")
    plt.xlabel("Maturity (years)")
    plt.ylabel("Rate (%, continuously compounded)")
    plt.title("US Treasury spot curve")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig("results/yield_curve.png", dpi=120)
    plt.show()


if __name__ == "__main__":
    main()
