import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import sys
from pathlib import Path

# ====================== CONFIGURATION ======================
CSV_FILE = "simulation_Os_Hr.csv"
NUM_BINS = 80
BAR_ALPHA = 0.75

# Actual study results (enter them here!)
#   None   -> value not available, will be skipped
#   np.inf -> median not reached in the study
STUDY_RESULTS = {
    'mOsBat': 14.7,
    'mOsGps': 24,
    'HR':     0.59,
    'pVal':   0.035,
}
STUDY_COLOR = 'limegreen'

SIGNIFICANCE_LEVEL = 0.0446

COLUMNS = ['mOsBat', 'mOsGps', 'HR', 'pVal']


# ====================== LOAD DATA ======================
def load_data(file_path: str) -> pd.DataFrame:
    path = Path(file_path)
    if not path.exists():
        raise FileNotFoundError(f"File not found: {path}")

    df = pd.read_csv(path)
    print(f"✅ File loaded: {len(df)} rows")
    print(f"Columns: {list(df.columns)}")
    print(df.head(3))

    if 'weight' not in df.columns:
        raise ValueError("Column 'weight' not found!")

    total_weight = df['weight'].sum()
    print(f"Total weight: {total_weight:.6f}")

    return df


# ====================== WEIGHTED QUANTILE / MEDIAN ======================
def weighted_quantile(data: np.ndarray, weights: np.ndarray, q: float) -> float:
    """Weighted quantile (q in [0,1]) with linear interpolation.
    inf/nan ("not reached") are sorted to the end; if the quantile falls
    into this mass, the result is inf."""
    data = np.where(np.isnan(data), np.inf, data)
    sorted_idx = np.argsort(data)
    sorted_data = data[sorted_idx]
    sorted_weights = weights[sorted_idx]

    cum_weights = np.cumsum(sorted_weights)
    target = q * cum_weights[-1]
    idx = np.searchsorted(cum_weights, target)

    if idx == 0:
        return sorted_data[0]
    if idx >= len(sorted_data):
        return sorted_data[-1]

    x_before, x_after = sorted_data[idx - 1], sorted_data[idx]
    if not (np.isfinite(x_before) and np.isfinite(x_after)):
        return x_after

    w_before, w_after = cum_weights[idx - 1], cum_weights[idx]
    if w_after == w_before:
        return x_before
    return x_before + (target - w_before) / (w_after - w_before) * (x_after - x_before)


def weighted_median(data: np.ndarray, weights: np.ndarray) -> float:
    return weighted_quantile(data, weights, 0.5)


# ====================== STUDY PERCENTILES ======================
def study_percentile(data: np.ndarray, weights: np.ndarray, value: float) -> dict:
    """Percentile rank of a study value within the weighted simulation distribution.

    All runs (including 'not reached' = inf/nan) count towards the total mass.
    - p_below : P(X <  value)
    - p_leq   : P(X <= value)
    - p_mid   : mid-rank = P(X < value) + 0.5 * P(X == value)
    - p_above : P(X >= value)
    - p_two   : two-sided value 2*min(P(X<=value), P(X>=value)), max 1
    """
    total = weights.sum()
    d = np.where(np.isnan(data), np.inf, data)

    below = weights[d < value].sum() / total
    equal = weights[d == value].sum() / total
    p_leq = below + equal
    p_above = 1.0 - below
    return {
        'p_below': below,
        'p_leq': p_leq,
        'p_mid': below + 0.5 * equal,
        'p_above': p_above,
        'p_two': min(1.0, 2 * min(p_leq, p_above)),
    }


def study_available(col: str) -> bool:
    return STUDY_RESULTS.get(col) is not None


def study_label(df: pd.DataFrame, col: str) -> str:
    """Legend text including percentile for plots."""
    val = STUDY_RESULTS[col]
    pr = study_percentile(df[col].values, df['weight'].values, val)
    if np.isfinite(val):
        return f"Study: {val:.3f} (P{pr['p_mid'] * 100:.1f})"
    return f"Study: not reached (P{pr['p_mid'] * 100:.1f})"


def print_study_percentiles(df: pd.DataFrame):
    print("\n" + "=" * 70)
    print("PERCENTILES OF THE STUDY RESULTS WITHIN THE SIMULATION")
    print("=" * 70)

    weights = df['weight'].values
    any_found = False

    for col in COLUMNS:
        if not study_available(col):
            continue
        any_found = True
        val = STUDY_RESULTS[col]
        data = df[col].values
        pr = study_percentile(data, weights, val)

        print(f"\n{col:8}  Study value: {val}")
        print(f"   P(X <  study)           : {pr['p_below']:.4%}")
        print(f"   P(X <= study)           : {pr['p_leq']:.4%}")
        print(f"   Percentile (mid-rank)   : {pr['p_mid'] * 100:.2f}")
        print(f"   P(X >= study)           : {pr['p_above']:.4%}")
        print(f"   Two-sided 2*min(...)    : {pr['p_two']:.4f}")

        qs = [0.025, 0.05, 0.25, 0.5, 0.75, 0.95, 0.975]
        qv = [weighted_quantile(data, weights, q) for q in qs]
        print("   Simulated quantiles     : " +
              ", ".join(f"P{q * 100:g}={v:.4f}" for q, v in zip(qs, qv)))

    if not any_found:
        print("\n(No study values entered in STUDY_RESULTS.)")


# ====================== WEIGHTED STATISTICS ======================
def print_weighted_statistics(df: pd.DataFrame):
    print("\n" + "=" * 70)
    print("WEIGHTED STATISTICAL ANALYSIS")
    print("=" * 70)

    weights = df['weight'].values

    for col in COLUMNS:
        data = df[col].values
        fin = np.isfinite(data)
        frac_not_reached = weights[~fin].sum() / weights.sum()

        d, w = data[fin], weights[fin]
        mean = np.average(d, weights=w)
        std = np.sqrt(np.average((d - mean) ** 2, weights=w))

        print(f"\n{col:12}")
        if frac_not_reached > 0:
            print(f"   Median not reached (weighted): {frac_not_reached:.2%}")
            print(f"   Mean/std below: only over runs where the median was reached (conditional, biased downwards)")
        print(f"   Weighted mean   : {mean:.4f}")
        print(f"   Weighted median : {weighted_median(data, weights):.4f}")
        print(f"   Weighted std    : {std:.4f}")

    mask = df['pVal'] < SIGNIFICANCE_LEVEL
    weight_below = weights[mask].sum()
    print("\n" + "-" * 70)
    print(f"Fraction with pVal < {SIGNIFICANCE_LEVEL}: {weight_below / weights.sum():.4%}")
    print(f"Weight below SIGNIFICANCE_LEVEL        : {weight_below:.6f}")


# ====================== WEIGHTED DENSITIES ======================
def plot_weighted_pdf_from_ecdf_diff(df: pd.DataFrame):
    weights_all = df['weight'].values
    total_weight = weights_all.sum()

    fig, axes = plt.subplots(2, 2, figsize=(18, 9), constrained_layout=True)
    axes = axes.ravel()

    for ax, col in zip(axes, COLUMNS):
        data_all = df[col].values
        fin = np.isfinite(data_all)
        data, weights = data_all[fin], weights_all[fin]
        frac_not_reached = 1.0 - weights.sum() / total_weight

        bin_edges = np.linspace(data.min(), data.max(), NUM_BINS + 1)
        bin_width = bin_edges[1] - bin_edges[0]

        order = np.argsort(data)
        cum_norm = np.cumsum(weights[order]) / total_weight   # normalized to all runs
        bin_cum = np.interp(bin_edges, data[order], cum_norm, left=0.0, right=cum_norm[-1])
        densities = np.diff(bin_cum) / bin_width

        ax.bar(bin_edges[:-1], densities, width=bin_width, align='edge',
               alpha=BAR_ALPHA, color='skyblue', edgecolor='black', linewidth=0.4)
        ax.plot(bin_edges[:-1] + bin_width / 2, densities, color='blue', linewidth=1.8)

        mean = np.average(data, weights=weights)
        med = weighted_median(data_all, weights_all)
        ax.axvline(mean, color='red', linestyle='--', linewidth=2.5,
                   label=f'Weighted mean (reached only): {mean:.3f}')
        if np.isfinite(med):
            ax.axvline(med, color='orange', linestyle='-', linewidth=2.5,
                       label=f'Weighted median: {med:.3f}')
        else:
            ax.plot([], [], ' ', label='Weighted median: not reached')

        # --- Study result ---
        if study_available(col):
            lbl = study_label(df, col)
            if np.isfinite(STUDY_RESULTS[col]):
                ax.axvline(STUDY_RESULTS[col], color=STUDY_COLOR, linestyle='-',
                           linewidth=3, label=lbl)
            else:
                ax.plot([], [], ' ', label=lbl)

        title = f'Weighted density - {col}'
        if frac_not_reached > 0:
            title += f'  ({frac_not_reached:.1%} Median not reached)'
        ax.set_title(title, fontsize=13, fontweight='bold')
        ax.set_xlabel(col)
        ax.set_ylabel('Density')
        ax.legend()
        ax.grid(True, alpha=0.3)

    plt.suptitle('Weighted density functions (from ECDF differences)',
                 fontsize=16, fontweight='bold')


def plot_hexbin_kde(df: pd.DataFrame):
    fig, axes = plt.subplots(1, 2, figsize=(16, 7))

    for ax, y_col, cmap in zip(axes, ['mOsGps', 'HR'], ['viridis', 'plasma']):
        d = df[np.isfinite(df[['mOsBat', y_col]].to_numpy()).all(axis=1)]
        hb = ax.hexbin(d['mOsBat'], d[y_col],
                       C=d['weight'].values, reduce_C_function=np.sum,
                       gridsize=120, cmap=cmap, mincnt=1)
        plt.colorbar(hb, ax=ax, label='Weighted sum')

        # --- Study result ---
        sx, sy = STUDY_RESULTS['mOsBat'], STUDY_RESULTS[y_col]
        handles = False
        if sx is not None and np.isfinite(sx):
            ax.axvline(sx, color=STUDY_COLOR, linestyle='--', linewidth=1.5, alpha=0.9)
            handles = True
        if sy is not None and np.isfinite(sy):
            ax.axhline(sy, color=STUDY_COLOR, linestyle='--', linewidth=1.5, alpha=0.9)
            handles = True
        if sx is not None and sy is not None and np.isfinite(sx) and np.isfinite(sy):
            ax.scatter([sx], [sy], marker='*', s=450, color=STUDY_COLOR,
                       edgecolor='black', linewidth=1.2, zorder=5,
                       label=f'Study: mOsBat={sx:.2f}, {y_col}={sy:.2f}')
        if handles and ax.get_legend_handles_labels()[0]:
            ax.legend(loc='best')

        ax.set_xlabel('mOsBat')
        ax.set_ylabel(y_col)
        ax.set_title(f'Hexbin: {y_col} (finite values only)')

# ====================== MAIN ======================
def main():
    try:
        df = load_data(CSV_FILE)
        print_weighted_statistics(df)
        print_study_percentiles(df)
        plot_weighted_pdf_from_ecdf_diff(df)
        plot_hexbin_kde(df)
        plt.show()

    except Exception as e:
        print(f"❌ Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
