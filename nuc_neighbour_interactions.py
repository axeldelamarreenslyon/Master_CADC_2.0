"""
Exact nucleosome-resolved interactions around a set of regions (CENs, Mcd1 peaks, ...),
for one or several replicates.

Usage:
  python nuc_neighbour_interactions.py --pairs rep1.pairwise.mono.bed rep2.pairwise.mono.bed \
      --names rep1 rep2 --nucs Nucs.bed --regions Mcd1_stringent.100.bed --label Mcd1 \
      [--pick random --n-random 10]  or  [--pick ranked --min-pairs 100]

  --pairs    one or more UNFILTERED pair files (no distance selection), one per replicate
  --names    optional replicate names (default: file names without extension)
  --nucs     nucleosome bed (all nucleosomes)
  --regions  regions bed (e.g. CEN.100.bed, Mcd1_stringent.100.bed); optional +/- strand column
  --label    prefix for outputs, also used as the anchor label on the x axis
  --max-n    furthest neighbouring nucleosome on each side, -N ... +N (default 6)
  --pick     how regions are chosen for the individual figure when there are > 16:
             'random' (default): --n-random random regions (default 10, seed 1)
             'ranked': 4 highest, 4 median and 4 lowest trans
  --n-random number of random regions for --pick random (default 10)
  --min-pairs  coverage needed to be picked with --pick ranked (default 100)
  --per-pair use the old per-pair normalisation (see below); default is per anchor footprint

Method (per replicate):
  Each footprint is assigned to the nucleosome containing its centre.
  Anchor = nucleosome whose centre is closest to the region centre (= CEN nucleosome for CENs).
  Pairs with a footprint on the anchor are classed by the partner footprint:
  same nucleosome -> trans (0), -1 ... -N and +1 ... +N nucleosomes away (N = --max-n).
  Default normalisation = per anchor footprint, TRANS x 2 (sister-copy correction):
    a trans pair contains TWO anchor footprints (sister copies N_A and N_B), each of
    which found its partner in trans; a +-k pair contains ONE anchor footprint.
    anchor_footprints = anchored_pairs + trans pairs
    trans % = 2 x trans pairs / anchor_footprints x 100
    +-k %   =     +-k pairs   / anchor_footprints x 100
    = probability that a given copy of the nucleosome contacts its sister vs its neighbour.
    Raw counts in the CSV are not doubled; see the STEP 4 comments for details.
  With --per-pair: % = pairs / anchored_pairs x 100 (trans not doubled).
  With a strand column in the regions bed, -/+ are oriented; otherwise genomic left/right.

Outputs:
  LABEL_<rep>_neighbour_counts.csv   one per replicate (same columns as before)
  LABEL_all_replicates_long.csv      all replicates stacked, with a 'replicate' column
  LABEL_pooled.pdf/.png              per replicate: mean % across regions; bars = mean of
                                     replicates, error bars = SD across replicates, dots = replicates
  LABEL_individual.pdf/.png          all regions if <= 16; otherwise --n-random random regions
                                     (--pick random, default) or 3 rows x 4: the 4 highest, 4 median
                                     and 4 lowest regions by trans (--pick ranked), among regions
                                     with >= --min-pairs anchored pairs (default 100);
                                     bars = mean of replicates, dots = replicates
"""
import argparse, os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams['pdf.fonttype'] = 42; plt.rcParams['font.family'] = 'Arial'; plt.rcParams['font.size'] = 8

ap = argparse.ArgumentParser()
ap.add_argument("--pairs", nargs="+", required=True)
ap.add_argument("--names", nargs="+")
ap.add_argument("--nucs", required=True)
ap.add_argument("--regions", required=True)
ap.add_argument("--label", required=True)
ap.add_argument("--max-n", type=int, default=6,
                help="furthest neighbour shown on each side: -N ... +N (default 6)")
ap.add_argument("--pick", choices=["random", "ranked"], default="random",
                help="individual panels when > 16 regions: random (default) or ranked")
ap.add_argument("--n-random", type=int, default=10,
                help="number of random regions shown with --pick random (default 10, seed 1)")
ap.add_argument("--min-pairs", type=int, default=100,
                help="min anchored pairs (summed over replicates) for a region to be picked "
                     "for the highest/median/lowest panels (default 100)")
ap.add_argument("--per-pair", action="store_true",
                help="old normalisation: pairs / anchored pairs, trans not doubled")
a = ap.parse_args()
names = a.names or [os.path.basename(f).split(".")[0] for f in a.pairs]
assert len(names) == len(a.pairs), "--names must match --pairs"
label = a.label

# =============================================================================
# STEP 1 - Number every nucleosome along its chromosome
# -----------------------------------------------------------------------------
# Nucs.bed is sorted by chromosome and start, and each nucleosome gets a running
# number ('idx') along its chromosome: 0, 1, 2, ...
# Neighbouring nucleosomes therefore have consecutive numbers: if the anchor
# nucleosome is number 412, its +1 neighbour is 413 and its -2 neighbour is 410.
# The centre of each nucleosome ('mid') is stored for choosing anchors (step 2).
#
# CAVEAT: "+1" means the next nucleosome CALLED in Nucs.bed, not necessarily the
# next one physically present. If the caller missed a nucleosome, everything
# beyond it shifts by one (the real +2 is counted as +1). Likewise, if the anchor
# sits next to a large nucleosome-depleted region, the +1 across it may be
# several hundred bp away.
# =============================================================================
nucs = pd.read_csv(a.nucs, sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "s", "e"]).dropna()
nucs = nucs.sort_values(["chr", "s"]).reset_index(drop=True)
nucs["idx"] = nucs.groupby("chr").cumcount()      # running number along each chromosome
nucs["mid"] = (nucs.s + nucs.e) / 2               # nucleosome centre

# Read the regions bed (CEN.100.bed, Mcd1 peaks, ...). If it has a +/- column,
# that orientation is used later to flip -/+ for minus-strand regions.
reg = pd.read_csv(a.regions, sep="\t", header=None).dropna(how="all")
strand_col = next((c for c in reg.columns[3:] if set(reg[c].astype(str)) <= {"+", "-"}), None)
reg["strand"] = reg[strand_col] if strand_col is not None else "+"
reg = reg.rename(columns={0: "chr", 1: "s", 2: "e"}).dropna(subset=["s"])
reg[["s", "e"]] = reg[["s", "e"]].astype(int)
roman = "I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI".split()
def rname(r):
    if label.upper().startswith("CEN") and r.chr[3:] in roman: return f"CEN {r.chr[3:]}"
    return f"{r.chr}:{r.s}-{r.e}"
# =============================================================================
# STEP 2 - Choose the anchor nucleosome for each region (CEN or Mcd1 peak)
# -----------------------------------------------------------------------------
# This is where the regions bed meets Nucs.bed. It is not a bedtools intersect:
# for each region we take its centre, (start + end) / 2, and pick the nucleosome
# on the same chromosome whose centre is closest. That nucleosome's number
# becomes the anchor 'k' for the region.
#   - For CEN.100 windows this is the CEN nucleosome.
#   - For Mcd1 peaks, about a third have their centre in a linker; they get the
#     nearest nucleosome instead. 'anchor_contains_centre' (True/False, in the
#     output CSV) records whether the region centre actually lies inside the
#     anchor nucleosome.
# Anchors are chosen once, so they are identical for all replicates.
# =============================================================================
anchors = []
for _, w in reg.iterrows():
    g = nucs[nucs.chr == w.chr]                                    # nucleosomes on this chromosome
    centre = (w.s + w.e) / 2                                       # region centre
    an = g.iloc[np.argmin(np.abs(g.mid.values - centre))]          # closest nucleosome = anchor
    anchors.append((rname(w),                                      # region name for tables/plots
                    w.chr,
                    an.idx,                                        # k = anchor number
                    w.strand,
                    f"{an.chr}:{int(an.s)}-{int(an.e)}",           # anchor coordinates
                    bool(an.s <= centre < an.e)))                  # centre inside anchor?

# =============================================================================
# STEP 3 - Assign each read footprint to a nucleosome
# -----------------------------------------------------------------------------
# For every pair in pairwise.mono.bed we use the centre of each footprint
# (column 5 for the first footprint, column 14 for the second).
# np.searchsorted finds the last nucleosome whose start is at or before that
# centre. If the centre is also before that nucleosome's end, the footprint
# gets that nucleosome's number. Otherwise the centre lies in a linker and the
# footprint gets -1 (= not on a nucleosome).
# Every pair ends up with two numbers, i1 and i2.
# =============================================================================
def assign(ch, m):
    """ch = chromosome of each footprint, m = footprint centre.
    Returns the number (idx) of the nucleosome containing m, or -1 if in a linker."""
    out = np.full(len(m), -1)
    for c, g in nucs.groupby("chr"):
        sel = np.where((ch == c).values)[0]                        # footprints on this chromosome
        i = np.searchsorted(g.s.values, m[sel], side="right") - 1  # last nucleosome starting <= centre
        ok = (i >= 0) & (m[sel] < g.e.values[np.clip(i, 0, None)])  # ... and centre before its end
        out[sel] = np.where(ok, i, -1)                             # -1 = linker
    return out

# positions plotted: -N ... -1, anchor (0 = trans), +1 ... +N   (N = --max-n, default 6)
N = a.max_n
pos = list(range(-N, N + 1))
xl = [f"{p:+d}" if p else (label if len(label) <= 5 else "anchor") for p in pos]
NP = len(pos)                                      # number of bars
allres = []
for f, rep in zip(a.pairs, names):
    df = pd.read_csv(f, sep="\t", header=None, usecols=[0, 4, 9, 13], names=["c1", "m1", "c2", "m2"])
    df = df[df.c1 == df.c2]                        # same-chromosome pairs only
    df["i1"] = assign(df.c1, df.m1.values)         # nucleosome number of footprint 1
    df["i2"] = assign(df.c2, df.m2.values)         # nucleosome number of footprint 2
    by_chr = {c: g for c, g in df.groupby("c1")}

    # =========================================================================
    # STEP 4 - Classify each pair by the difference between the two numbers
    # -------------------------------------------------------------------------
    # Keep the pairs with at least one footprint on the anchor k, take the other
    # footprint as the partner, and compute side = partner - anchor:
    #   0       -> both footprints on the same nucleosome -> TRANS (a single DNA
    #              molecule cannot contain the same nucleosome twice, so the two
    #              fragments come from two molecules: sister chromatids/homologues)
    #   +1 / -1 -> partner on the next nucleosome to the right / left
    #   +-2 ... +-N -> two ... N nucleosomes away (N = --max-n, default 6)
    #   999     -> partner footprint in a linker (not on a called nucleosome)
    # Pairs with side = 999 or beyond +-N are not plotted but ARE counted in the
    # denominator. This is exact nucleosome matching: no distance cut-off.
    #
    # -------------------------------------------------------------------------
    # SISTER-COPY CORRECTION: WHY TRANS IS MULTIPLIED BY 2  (default behaviour)
    # -------------------------------------------------------------------------
    # After replication each nucleosome position N exists as two sister copies,
    # N_A (chromatid A) and N_B (chromatid B). Look at what each pair contains:
    #
    #   trans pair :  N_A ---- N_B      -> TWO footprints on the anchor; BOTH
    #                                      copies of N found their partner in trans
    #   +1 pair    :  N_A ---- N+1_A    -> ONE footprint on the anchor; one copy
    #                                      of N found its neighbour
    #
    # Counting per pair therefore underweights trans by a factor of 2. We count
    # per ANCHOR FOOTPRINT instead and ask, for each copy of N, where its
    # partner is:
    #
    #   anchor_footprints = anchored_pairs + trans pairs   (trans pairs hold 2)
    #   trans %  = 2 x trans pairs / anchor_footprints x 100
    #   +-k %    =    +-k pairs    / anchor_footprints x 100
    #
    # Each % is then the probability that a given copy of the nucleosome
    # contacts its sister (trans) or its own -1/+1 ... -N/+N neighbour, and
    # all bars share the same denominator, so they are directly comparable.
    #
    # Equivalent view: there is 1 possible trans contact (N_A-N_B) but 2
    # possible +1 contacts (N_A-N+1_A and N_B-N+1_B). Multiplying trans by 2
    # (what we do) and dividing the neighbours by 2 give the same trans/+1
    # ratio; only the absolute scale differs. Do NOT apply both.
    #
    # Notes:
    #   - -1 and +1 are kept separate, so no extra halving for the two sides.
    #   - The +-k categories also contain trans-neighbour contacts (N_A-N+1_B),
    #     indistinguishable from cis by sequence; minor if trans is rare.
    #   - The raw counts in the CSV ('0', '1', ...) are NOT doubled; only the
    #     '%' columns are. 'anchor_footprints' gives the denominator used.
    #
    # With --per-pair: old normalisation, % = pairs / anchored pairs x 100,
    # trans not doubled.
    #
    # Worked example, CEN III: the CEN window centre is 114,447; the closest
    # nucleosome is chrIII:114383-114529 (= k). A pair with one footprint centred
    # at 114,450 (inside k) and the other at 114,690 (inside chrIII:114615-114761,
    # = k+1) is counted as +1, whatever the distance between the footprints
    # (here 240 bp, which the old 130-200 bp window would have missed).
    # =========================================================================
    rows = []
    for nm, ch, k, strand, anc, cc in anchors:
        sub = by_chr.get(ch, df.iloc[:0])
        sub = sub[(sub.i1 == k) | (sub.i2 == k)]                  # pairs touching the anchor
        partner = np.where(sub.i1 == k, sub.i2, sub.i1)           # the other footprint's nucleosome
        side = np.where(partner >= 0, partner - k, 999)           # 999 = partner in a linker
        if strand == "-": side = np.where(side == 999, 999, -side)  # orient minus-strand regions
        r = {"region": nm, "anchor_nuc": anc, "anchor_contains_centre": cc, "anchored_pairs": len(sub)}
        for p in pos: r[str(p)] = int((side == p).sum())                                 # counts
        if a.per_pair:
            denom = len(sub)                                       # pairs touching the anchor
            weight = {p: 1 for p in pos}
        else:
            denom = len(sub) + r["0"]                              # anchor footprints (trans pairs count twice)
            weight = {p: (2 if p == 0 else 1) for p in pos}        # each trans pair = 2 anchor footprints
        r["anchor_footprints"] = len(sub) + r["0"]
        for p in pos: r[f"{p}_%"] = weight[p] * r[str(p)] / denom * 100 if denom else np.nan  # % input
        rows.append(r)
    res = pd.DataFrame(rows); res.to_csv(f"{label}_{rep}_neighbour_counts.csv", index=False)
    res.insert(0, "replicate", rep); allres.append(res)
    print(f"{rep}: {len(df)} pairs, {res.anchored_pairs.sum()} anchored, trans {res['0'].sum()}")
long = pd.concat(allres, ignore_index=True)
long.to_csv(f"{label}_all_replicates_long.csv", index=False)

def style(ax, title):
    ax.set_xticks(range(NP)); ax.set_xticklabels(xl, rotation=90 if N > 4 else 45,
                                                 ha="center" if N > 4 else "right")
    ax.get_xticklabels()[N].set_color("#4fa02f"); ax.get_xticklabels()[N].set_fontweight("bold")
    ax.set_title(title, fontsize=8)
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    for s_ in ("left", "bottom"): ax.spines[s_].set_linewidth(0.8)
    ax.tick_params(width=0.8)
def panel(ax, rep_vals, title, show_err=True):
    rep_vals = np.asarray(rep_vals, float)            # replicates x 7
    m = np.nanmean(rep_vals, 0)
    err = np.nanstd(rep_vals, 0, ddof=1) if (show_err and len(rep_vals) > 1) else None
    ax.bar(range(NP), m, yerr=err, capsize=2.5, error_kw=dict(lw=0.8, capthick=0.8),
           color=["#e6e6e6"] * N + ["#4fa02f"] + ["#e6e6e6"] * N, edgecolor="black", linewidth=0.8, width=0.7)
    if len(rep_vals) > 2:                     # replicate dots only with 3+ replicates
        jit = np.linspace(-0.15, 0.15, len(rep_vals))
        for j, v in enumerate(rep_vals):
            ax.scatter(np.arange(NP) + jit[j], v, s=5, color="black", zorder=3, lw=0, clip_on=False)
    style(ax, title)
    ax.set_ylim(bottom=0)                     # x axis sits exactly at y = 0
    ax.margins(y=0); ax.autoscale(axis="y", tight=False); ax.set_ylim(bottom=0)

cols = [f"{p}_%" for p in pos]
ok = long[long.anchored_pairs > 0]
per_rep = ok.groupby("replicate", sort=False)[cols].mean().loc[names]
per_rep.to_csv(f"{label}_pooled_per_replicate.csv")
fig, ax = plt.subplots(figsize=(1.0 + 0.2 * NP, 2.2))
panel(ax, per_rep.values, f"Interactions of the {label}\nnucleosome ({ok.region.nunique()} regions, {len(names)} rep.)")
ax.set_ylabel("% input")
fig.tight_layout(); fig.savefig(f"{label}_pooled.pdf"); fig.savefig(f"{label}_pooled.png", dpi=300)

# -----------------------------------------------------------------------------
# Individual panels
#   <= 16 regions (e.g. CENs): all regions, in file order.
#   > 16 regions (e.g. Mcd1 peaks):
#     --pick random (default): --n-random regions picked at random (seed 1, so the
#       same regions every run and in every replicate). Change random_state below
#       to get another set.
#     --pick ranked: 3 rows x 4, chosen by trans score
#       top row    = 4 highest trans
#       middle row = 4 closest to the median trans
#       bottom row = 4 lowest trans
#   Trans score = mean of '0_%' across replicates (regions need data in every
#   replicate, and at least --min-pairs anchored pairs summed over replicates,
#   so that the extremes are not just low-coverage peaks with 1 or 0 events).
#   Ties (e.g. many peaks at 0) are broken by coverage: the region with more
#   anchor footprints is shown first, as its value is the most reliable.
#   Note: the extremes are partly selected by counting noise, so expect them to
#   be less extreme in an independent dataset.
# -----------------------------------------------------------------------------
regs = ok.region.unique()
if len(regs) <= 16:
    rows_show = [(None, list(regs))]
elif a.pick == "random":
    rows_show = [(None, list(pd.Series(regs).sample(min(a.n_random, len(regs)), random_state=1).values))]
else:
    cov_col = "anchor_footprints" if "anchor_footprints" in ok else "anchored_pairs"
    sc = ok.groupby("region").agg(score=("0_%", "mean"), cov=(cov_col, "sum"),
                                  pairs=("anchored_pairs", "sum"), nrep=("replicate", "nunique"))
    sc = sc[(sc.nrep == len(names)) & (sc.pairs >= a.min_pairs)]
    print(f"individual panels: {len(sc)} regions pass --min-pairs {a.min_pairs}")
    hi = sc.sort_values(["score", "cov"], ascending=[False, False]).head(4).index.tolist()
    lo = sc.sort_values(["score", "cov"], ascending=[True, False]).head(4).index.tolist()
    med = sc.score.median()
    mid = sc.assign(dist=(sc.score - med).abs()).drop(hi + lo) \
            .sort_values(["dist", "cov"], ascending=[True, False]).head(4) \
            .sort_values("score", ascending=False).index.tolist()
    rows_show = [("Highest trans", hi), (f"Median trans", mid), ("Lowest trans", lo)]
    print(f"individual panels: median trans score = {med:.2f}%")

ncol = 4; nrow = sum(int(np.ceil(len(r) / ncol)) for _, r in rows_show)
fig, axes = plt.subplots(nrow, ncol, figsize=(ncol * (0.6 + 0.15 * NP), 1.9 * nrow), sharey=True, squeeze=False)
row_i = 0
for row_label, rlist in rows_show:
    for j in range(0, len(rlist), ncol):
        for ax, rg in zip(axes[row_i], rlist[j:j + ncol]):
            sub = ok[ok.region == rg].set_index("replicate").reindex(names)
            panel(ax, sub[cols].values, f"{rg}\n(n = {int(sub.anchored_pairs.sum())})")
        for ax in axes[row_i][len(rlist[j:j + ncol]):]: ax.axis("off")
        axes[row_i, 0].set_ylabel(f"{row_label}\n% input" if (row_label and j == 0) else "% input")
        row_i += 1
fig.tight_layout(); fig.savefig(f"{label}_individual.pdf"); fig.savefig(f"{label}_individual.png", dpi=300)
