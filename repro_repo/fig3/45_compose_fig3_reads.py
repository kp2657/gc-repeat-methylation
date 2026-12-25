# SUPERSEDED rule (SuSiE + FINEMAP). Final rule = SuSiE + lead-SNP conditioning, see fig23/cond_rule.py. Not part of run_fig23_varonly_p50.sh.
"""39_compose_fig3_approved.py: composed Fig 3 in the approved (v20) layout. Env: F3_OUT, F23_OUT, F3_UNIV, F23_FIG1_OUT.
A flowchart funnel (gain/loss) | B called-allele statistic scatter | C Venn with Fig 2 Confirmed | D four example loci (allele length vs window methylation: grey common alleles, band p5-p95, dashed threshold, called alleles green; per-CpG track rows added when the track table exists) | E-H element/motif bars + odds ratios. Output F3_OUT/figs/fig3_composed_reads_INTERNAL.png/pdf."""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.patches import Circle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../fig23"); sys.path.insert(0, HERE + "/../config")
import lib_panels as LP  # also loads fontguard (Nimbus Sans)
import warnings; warnings.filterwarnings("ignore")
O = os.environ["F3_OUT"]; F = os.environ["F23_OUT"]; F1 = os.environ.get("F23_FIG1_OUT", os.path.expanduser("~/fig1_run/out/fig1/")); K = LP.OKI; PFX = os.environ.get("F3_PFX", "called"); TG = "dyn_" if PFX == "dyn" else ""; GR = "#009E73"
plt.rcParams.update({"font.size": 7, "axes.labelsize": 7.5, "axes.titlesize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "pdf.fonttype": 42})
O2 = F + 'finemap_f3rl_final_both095.csv'
NEWFIN = pd.read_csv(O2)
fin = {'gain': NEWFIN[NEWFIN.stat > 0].assign(confirmed=True), 'loss': NEWFIN[NEWFIN.stat < 0].assign(confirmed=True)}
TT = pd.read_csv(F + 'fig2_f3rl/locus_table.csv')
lt = pd.read_csv(os.environ["F3_UNIV"] + "/locus_table_ml2.tsv", sep="\t").rename(columns={"new_index": "bed_idx"}).merge(pd.read_csv(F1 + "locus_catalog_features.csv")[["LocusId", "GencodeGeneName"]], on="LocusId", how="left").set_index("bed_idx")
MOT = lt.ReferenceMotif.str.len(); en = None
cand = pd.read_csv(O + "/cand_alleles_INTERNAL.csv"); cloud = pd.read_csv(O + "/common_cloud_INTERNAL.csv"); calls = pd.read_csv(O + "/calls.csv").set_index("bed_idx")
f2 = pd.read_csv(F + "fig_sum_final_fm95/final_loci.csv")
c2 = set(f2.loc[f2.confirmed.astype(bool), "bed_idx"].astype(int))
conf = {d: fin[d] for d in fin}; cb = {d: set(conf[d].bed_idx.astype(int)) for d in conf}
def m(n): return '{:,}'.format(int(n))
def let(ax, s, dx=-0.02): ax.text(dx, 1.04, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
fig = plt.figure(figsize=(8.6, 17.0)); gs = GridSpec(3, 1, figure=fig, height_ratios=[1.15, 2.6, 2.9], hspace=0.36, left=0.12, right=0.985, top=0.975, bottom=0.06)
r0 = GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[0], width_ratios=[2.0, 1.05, 1.15], wspace=0.34)
a = fig.add_subplot(r0[0]); GE = '\u2265'
NG, NL = len(fin['gain']), len(fin['loss'])
a.set_xlim(0, 1); a.set_ylim(0, 1); a.axis('off')
def bx(x0, y0, w, h, top, sub, fc='#F2F2F2'):
    a.add_patch(plt.Rectangle((x0, y0), w, h, fc=fc, ec='#555555', lw=.7)); a.text(x0 + w / 2, y0 + h * .66, top, ha='center', va='center', fontsize=7, fontweight='bold'); a.text(x0 + w / 2, y0 + h * .28, sub, ha='center', va='center', fontsize=5.5)
def ar(x0, y0, x1, y1): a.annotate('', xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle='->', lw=.7, color='#333333'))
bx(.15, .86, .7, .12, '3,733', 'autosomal outlier loci'); ar(.5, .86, .5, .80)
bx(.15, .68, .7, .12, '2,589', 'data filter'); ar(.5, .68, .5, .62)
bx(.15, .50, .7, .12, '542', 'discovery'); ar(.5, .50, .5, .44)
bx(.15, .32, .7, .12, '366', 'replicated')
a.text(.5, .265, 'SuSiE and FINEMAP PIP ' + GE + ' 0.95', ha='center', va='center', fontsize=5.5)
ar(.38, .235, .27, .185); ar(.62, .235, .73, .185)
bx(.06, .04, .42, .14, str(NG), 'gain', '#CDEBE2'); bx(.52, .04, .42, .14, str(NL), 'loss', '#EED3E1')
let(a, 'A', 0.0)
GN, LS = '#009E73', '#CC79A7'
b = fig.add_subplot(r0[1])
t = TT[TT.p.notna()].copy()
cbm = set(NEWFIN.bed_idx.astype(int)); repm = t.replicated.fillna(False).astype(bool).values
isf = t.bed_idx.astype(int).isin(cbm).values
x = np.sign(t.stat.values) * np.log10(1 + np.abs(t.stat.values)); y = t.eta2.values
b.scatter(x[~repm], y[~repm], s=2, c='#DDDDDD', lw=0, rasterized=True, label='not replicated (%s)' % m((~repm).sum()))
b.scatter(x[repm & ~isf], y[repm & ~isf], s=3, c='#999999', lw=0, rasterized=True, label='replicated, not fine-mapped (%s)' % m((repm & ~isf).sum()))
for d_, col_ in (('gain', GN), ('loss', LS)):
    k_ = isf & ((t.stat.values > 0) if d_ == 'gain' else (t.stat.values < 0))
    b.scatter(x[k_], y[k_], s=5, c=col_, lw=0, rasterized=True, label='%s (%s)' % (d_, m(k_.sum())))
b.axvline(0, color='k', lw=.4)
b.set_xlabel('association statistic (signed log10(1 + |z|))'); b.set_ylabel('variance explained (eta2)')
b.legend(frameon=False, fontsize=5.5, loc='upper right'); b.spines[['top', 'right']].set_visible(False); let(b, 'B', -0.02)
cg = GridSpecFromSubplotSpec(2, 1, subplot_spec=r0[2], hspace=0.2)
c2g = set(f2.loc[f2.confirmed.astype(bool) & (f2.sign > 0), 'bed_idx'].astype(int)); c2l = set(f2.loc[f2.confirmed.astype(bool) & (f2.sign < 0), 'bed_idx'].astype(int))
for ii, (ttl, s2_, s3_, cc_) in enumerate((('gain', c2g, cb['gain'], GN), ('loss', c2l, cb['loss'], LS))):
    c = fig.add_subplot(cg[ii]); both_ = len(s2_ & s3_); r2_ = np.sqrt(len(s2_)); r1_ = np.sqrt(len(s3_)); x1_ = r2_ + r1_ * .55
    c.add_patch(Circle((0, 0), r2_, fc='#0072B2', alpha=0.35, ec='k', lw=0.6)); c.add_patch(Circle((x1_, 0), r1_, fc=cc_, alpha=0.45, ec='k', lw=0.6))
    c.set_xlim(-r2_ * 1.1, x1_ + r1_ * 1.1); c.set_ylim(-r2_ * 1.25, r2_ * 1.35); c.set_aspect('equal'); c.axis('off')
    c.text(0, 0, m(len(s2_) - both_), ha='center', va='center', fontsize=7); c.text(x1_ + r1_ * .2, 0, m(len(s3_) - both_), ha='center', va='center', fontsize=7)
    c.text(r2_ * 0.9, -r2_ * 1.15, 'shared: %d' % both_, ha='center', fontsize=6)
    c.text(0, r2_ * 1.08, 'Fig 2 ' + ttl, ha='center', fontsize=6); c.text(x1_, r1_ * 1.08, 'Fig 3 ' + ttl, ha='center', fontsize=6)
    if ii == 0: let(c, 'C', 0.0)
NMS = {85918: 'LINGO3', 12226: 'AFF3'}
ex = []; chosen_ = []
TLx = pd.read_csv(O + '/tracks_loci.csv').set_index('bed_idx'); TRx = set(pd.read_csv(O + '/tracks_INTERNAL.csv', usecols=['bed_idx']).bed_idx)
for d in ('gain', 'loss'):
    k_n = 0
    HPx = pd.read_csv(O + '/het_paired_f3rl.csv').set_index('bed_idx'); qd = conf[d][conf[d].bed_idx.astype(int).isin(HPx.index)].copy(); qd['md'] = HPx.loc[qd.bed_idx.astype(int), 'mean_d'].values; qd['npr'] = HPx.loc[qd.bed_idx.astype(int), 'n_pairs'].values; qd['ncp'] = TT.set_index('bed_idx').loc[qd.bed_idx.astype(int), 'w_ncpg'].values
    qd = qd[(qd.npr >= 10) & (qd.ncp >= 10) & (qd.md * (1 if d == 'gain' else -1) > 0)]; qd = qd.assign(a_=qd.md.abs()).sort_values('a_', ascending=False)
    for _, r in qd.iterrows():
        if int(r.bed_idx) not in TLx.index or int(r.bed_idx) not in TRx: continue
        if any(c_ == TLx.loc[int(r.bed_idx), 'chrom'] and abs(s_ - TLx.loc[int(r.bed_idx), 'start']) < 50000 for c_, s_ in chosen_): continue
        cc = cand[(cand.bed_idx == r.bed_idx) & (cand[d] == 1)]
        if cc.len_bp.round().nunique() >= 5 and len(cc) >= 20:
            ex.append((int(r.bed_idx), NMS.get(int(r.bed_idx)), d)); chosen_.append((TLx.loc[int(r.bed_idx), 'chrom'], TLx.loc[int(r.bed_idx), 'start'])); k_n += 1
            if k_n == 2: break
TR = pd.read_csv(O + "/tracks_INTERNAL.csv"); TL = pd.read_csv(O + "/tracks_loci.csv").set_index("bed_idx")
def stitch(v):
    v = np.array(v, float); m_ = np.isfinite(v)
    if 0 < m_.sum() < len(v): v[~m_] = np.interp(np.where(~m_)[0], np.where(m_)[0], v[m_])
    return v
def fillg(M):
    M = np.array(M, float)
    for r_ in range(M.shape[0]):
        v = M[r_]; m_ = np.isfinite(v)
        if 0 < m_.sum() < len(v): v[~m_] = np.interp(np.where(~m_)[0], np.where(m_)[0], v[m_])
        elif m_.sum() == 0: v[:] = 0
    return M
rng = np.random.default_rng(1); r1g = GridSpecFromSubplotSpec(4, 4, subplot_spec=gs[1], wspace=0.3, hspace=0.45, height_ratios=[1.1, 1.7, 0.7, 1.5])
for j, (bi, nm, d) in enumerate(ex):
    col = GN if d == "gain" else LS; mot = MOT.loc[bi]; cl = cloud[cloud.bed_idx == bi]; cd = cand[cand.bed_idx == bi]; cl_c = cd; ot = cd[cd[d] != 1]
    name = nm or ("%s:%s" % (TL.loc[bi, "chrom"], "{:,}".format(int(TL.loc[bi, "start"]))))
    t = TR[TR.bed_idx == bi].copy(); t["f"] = t.nmod / t["cov"].clip(lower=1); pos = np.sort(t.pos.unique()); t["k"] = t.pos.map({p_: k_ for k_, p_ in enumerate(pos)}); nC = len(pos)
    wk = sorted(t[t.in_win].k.unique()); rep = int(np.searchsorted(pos, TL.loc[bi, "start"]))
    def mat(g_):
        g = t[t.group == g_]; return g.assign(a=g.person.astype(str) + "_" + g.hp.astype(str)).pivot_table(index="a", columns="k", values="f").reindex(columns=range(nC)).values
    Mr = mat("common"); Mt = mat("called")
    Mr = Mr[np.isfinite(Mr).mean(1) >= 0.3]; Mt_ = Mt[np.isfinite(Mt).mean(1) >= 0.3]
    if len(Mt_) < 2: Mt_ = Mt[np.isfinite(Mt).mean(1) >= 0.1]
    Mt = Mt_; ri = rng.choice(len(Mr), min(24, len(Mr)), replace=False); ti = rng.choice(len(Mt), min(9, len(Mt)), replace=False)
    a0 = fig.add_subplot(r1g[0, j]); xx = np.arange(nC)
    a0.plot(xx, stitch(np.nanmean(Mr, 0)), color="k", lw=.7); a0.plot(xx, stitch(np.nanmean(Mt, 0)), color=col, lw=.9)
    if wk: a0.axvspan(min(wk), max(wk), color=col, alpha=.2, lw=0)
    a0.axvline(rep, color="k", ls=":", lw=.6); a0.set_ylim(0, 1.22); a0.set_yticks([0, .25, .5, .75, 1]); a0.set_xticks([]); a0.set_title("%s %s" % (name, d), pad=2, fontsize=7)
    rr_ = conf[d][conf[d].bed_idx.astype(int) == bi].iloc[0]; a0.text(0.98, 0.99, 'outlier - common %+.2f' % HPx.loc[bi, 'mean_d'] + chr(10) + '%d carrier alleles' % len(cd[cd[d] == 1]), transform=a0.transAxes, ha='right', va='top', fontsize=5.5)
    if j == 0: a0.set_ylabel("mean methylation"); let(a0, "D", -0.3)
    for nmr, Mm, ids, gi in (("reference\nalleles", Mr, ri, 1), ("outlier\nalleles", Mt, ti, 2)):
        h = fig.add_subplot(r1g[gi, j]); h.imshow(fillg(Mm[ids]), aspect="auto", cmap="YlOrBr", vmin=0, vmax=1, interpolation="nearest"); h.set_xticks([]); h.set_yticks([]); h.axvline(rep - .5, color="k", ls=":", lw=.6)
        if gi == 1:
            runs_ = np.split(np.array(wk), np.where(np.diff(wk) > 1)[0] + 1) if len(wk) else []
            for r_ in runs_: h.plot([r_[0] - .5, r_[-1] + .5], [-1.6, -1.6], color=col, lw=3, solid_capstyle="butt", clip_on=False)
            if j == 0: h.text(-0.04, -1.6, "association window", transform=h.get_yaxis_transform(), ha="right", va="center", fontsize=6, color=col, clip_on=False)
        for s_ in h.spines.values(): s_.set_visible(False)
        if j == 0: h.set_ylabel(nmr, labelpad=1, fontsize=7)
    h.set_xlabel("%d CpGs plotted; %d in window" % (nC, len(wk)), labelpad=1, fontsize=6.5)
    s_ = fig.add_subplot(r1g[3, j]); p5, p95, w = calls.loc[bi, ["p5", "p95", "w"]]; th = p95 + w if d == "gain" else p5 - w
    if len(cl) > 3000: cl = cl.sample(3000, random_state=1)
    s_.scatter(cl.len_bp / mot, cl.m, s=2, c="#999999", alpha=.25, lw=0, rasterized=True); s_.scatter(ot.len_bp / mot, ot.m, s=2, c="#999999", alpha=.25, lw=0, rasterized=True); s_.scatter(cl_c.len_bp / mot, cl_c.m, s=11, c=col, alpha=1, lw=.4, edgecolors="k")
    s_.axhspan(p5, p95, color='#999999', alpha=.22, lw=0, zorder=0); s_.text(0.02, 0.98, '%d%% of outlier alleles inside the common band' % round(100 * ((cl_c.m >= p5) & (cl_c.m <= p95)).mean()), transform=s_.transAxes, fontsize=5, va='top')
    s_.set_xscale("log"); s_.xaxis.set_minor_formatter(NullFormatter()); s_.set_ylim(-0.03, 1.03)
    s_.set_xlabel("allele length (repeat units)"); s_.spines[["top", "right"]].set_visible(False)
    if j == 0: s_.set_ylabel("region methylation")
rr = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[2], hspace=0.28)
for ri, (dd, letters) in enumerate((("gain", "EFGHIJ"), ("loss", "KLMNOP"))):
    en = pd.read_csv(F + 'feat_f3_reads_' + dd + '/enrichment_INTERNAL.csv')
    r2g = GridSpecFromSubplotSpec(1, 3, subplot_spec=rr[ri], wspace=0.34)
    ei = en[(en.group.isin(["Genomic element", "CpG island", "TSS"])) | ((en.group == "Motif") & (en.feature == "contains CpG"))].reset_index(drop=True)
    lab_i = [(("CGI " if g_ == "CpG island" else "TSS ") + f_.replace("intersecting", "overlap").replace("within 1 kb", "<1 kb")) if g_ in ("CpG island", "TSS") else (f_ if g_ == "Genomic element" else "motif has CpG") for g_, f_ in zip(ei.group, ei.feature)]
    el = en[en.group == "Motif size"].reset_index(drop=True); lab_l = [f_ + " bp" if str(f_).isdigit() else str(f_) for f_ in el.feature]
    em = en[(en.group == "Motif") & (en.feature != "contains CpG")].reset_index(drop=True); lab_m = list(em.feature)
    cc_ = GN if dd == "gain" else LS
    for j, (df_, lb, ttl) in enumerate([(ei, lab_i, "Genomic element, %s" % dd), (el, lab_l, "Repeat motif length, %s" % dd), (em, lab_m, "Repeat motif, %s" % dd)]):
        sp = GridSpecFromSubplotSpec(1, 2, subplot_spec=r2g[j], width_ratios=[1.1, 1], wspace=0.1); axb = fig.add_subplot(sp[0]); axf = fig.add_subplot(sp[1])
        LP.draw_enrichment(axb, axf, df_, lb, np.array([cc_] * len(df_)), fs=6.5); axb.set_title(ttl, fontsize=7, loc="left", pad=4); let(axb, letters[2 * j], -0.02); let(axf, letters[2 * j + 1], -0.05)
fig.text(0.12, 0.012, "Final set = replicated and both SuSiE and FINEMAP PIP ≥ 0.95 (one test); exposure = read-resolved outlier-allele length. Enrichment background: the 2,589 tested loci. Autosomes.", fontsize=5.5)
os.makedirs(O + "/figs", exist_ok=True); fig.text(0.5, 0.9995, ("Read-resolved outlier-allele length vs window methylation" if PFX == "dyn" else "Frozen p5/p95 band call rule"), ha="center", va="top", fontsize=7, color="#555555")
os.makedirs(O + "/figs", exist_ok=True); fig.savefig(O + "/figs/fig3_composed_reads_INTERNAL.png", dpi=300); fig.savefig(O + "/figs/fig3_composed_reads_INTERNAL.pdf"); print("saved", ex)
