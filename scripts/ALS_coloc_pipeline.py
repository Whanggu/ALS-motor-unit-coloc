"""ALS GWAS x eQTL colocalization (coloc ABF) and SMR across the motor unit.

Reproduces, from the files in ../data_extracted:
  results/ALS_coloc_SMR_GTEx_v8_full_4tissues.csv   GTEx v8 spinal cord, tibial nerve, skeletal muscle, blood
  results/ALS_coloc_SMR_NYGC_cervical.csv            NYGC ALS-cohort cervical spinal cord eQTL
  results/ALS_coloc_SMR_NYGC_lumbar.csv              NYGC ALS-cohort lumbar spinal cord eQTL
  results/ALS_trait_coloc_FinnGen_R12.csv            ALS vs FinnGen R12 hypertension and BMI
  results/Fig3_ALS_motor_unit_coloc_heatmap.png

Data sources: ALS GWAS van Rheenen 2021 (GCST90027164, European, GRCh37);
GTEx v8 via eQTL Catalogue (QTD000201/281/286/356, GRCh38); NYGC spinal cord eQTL,
Humphrey 2023 (Zenodo 5248758, GRCh38); FinnGen R12 summary statistics (GRCh38).
Priors: p1 = p2 = 1e-4, p12 = 1e-5; W = 0.2^2 (case-control), 0.15^2 (quantitative).
Run:  python ALS_coloc_pipeline.py   (needs numpy, pandas, scipy, matplotlib)
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data_extracted"
OUT = HERE.parent / "results"; OUT.mkdir(exist_ok=True)

GENES = {"C9orf72":"ENSG00000147894","MOB3B":"ENSG00000120162","IFNK":"ENSG00000147896","MOBP":"ENSG00000168314",
 "RPSA":"ENSG00000168028","MYRIP":"ENSG00000170011","TNIP1":"ENSG00000145901","GPX3":"ENSG00000211445",
 "ANXA6":"ENSG00000197043","ERGIC1":"ENSG00000113719","ATP6V0E1":"ENSG00000113732","DUSP1":"ENSG00000120129",
 "KIF5A":"ENSG00000155980","DCTN2":"ENSG00000175203","PIP4K2C":"ENSG00000166908","TBK1":"ENSG00000183735",
 "XPOT":"ENSG00000184575","RASSF3":"ENSG00000153179","SCFD1":"ENSG00000092108","G2E3":"ENSG00000092140",
 "COCH":"ENSG00000100473","UNC13A":"ENSG00000130477","KCNN1":"ENSG00000105642","SLC9A8":"ENSG00000197818",
 "SPATA2":"ENSG00000158480","RNF114":"ENSG00000124226","SOD1":"ENSG00000142168","SCAF4":"ENSG00000156304",
 "TIAM1":"ENSG00000156299","C21orf2":"ENSG00000160226","RRP1":"ENSG00000160214","PFKL":"ENSG00000141959"}
SYM = {v: k for k, v in GENES.items()}
# ALS lead SNP -> (chromosome, GRCh38 position), and locus label
LEADS = {"rs2453555":(9,27563870,"C9orf72"),"rs631312":(3,39467477,"MOBP"),"rs10463311":(5,151031274,"TNIP1/GPX3"),
 "rs517339":(5,172927728,"ERGIC1"),"rs113247976":(12,57581917,"KIF5A"),"rs4075094":(12,64483273,"TBK1"),
 "rs229194":(14,30575975,"SCFD1/G2E3"),"rs12608932":(19,17641880,"UNC13A"),"rs17785991":(20,49822224,"SLC9A8"),
 "rs80265967":(21,31667290,"SOD1"),"rs75087725":(21,44333234,"CFAP410")}
PAL = {("A","T"),("T","A"),("C","G"),("G","C")}

def labf(b, se, W):
    V = se**2; z = b / se; r = W / (W + V); return 0.5 * (np.log(1 - r) + r * z**2)

def coloc(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    s1, s2, s12 = logsumexp(l1), logsumexp(l2), logsumexp(l1 + l2)
    h3 = np.log(p1) + np.log(p2) + s1 + s2 + np.log1p(-np.exp(min(s12 - (s1 + s2), -1e-12)))
    h = np.array([0, np.log(p1) + s1, np.log(p2) + s2, h3, np.log(p12) + s12])
    return np.exp(h - logsumexp(h))

def smr(bx, sx, by, sy):
    zx, zy = bx / sx, by / sy; T = zx**2 * zy**2 / (zx**2 + zy**2); return by / bx, stats.chi2.sf(T, 1)

def lead_of(chrom, pos):
    for rs, (c, p, lab) in LEADS.items():
        if c == chrom and abs(pos - p) <= 1_000_000: return rs
    return None

gw = pd.read_csv(DATA / "ALS_sumstats_EUR_leadloci_1Mb.txt", sep="\t")
gw["ea"], gw["oa"] = gw.effect_allele.str.upper(), gw.other_allele.str.upper()
gw_rs = gw[~gw.rsid.duplicated(keep=False)]
gw_pos = gw[~gw.duplicated(["chromosome", "base_pair_location"], keep=False)]
OFF = {rs: p - int(gw.loc[gw.rsid == rs, "base_pair_location"].iloc[0]) for rs, (c, p, _) in LEADS.items()}

def align(M):
    s = np.where((M.ea == M.q_alt) & (M.oa == M.q_ref), 1, np.where((M.ea == M.q_ref) & (M.oa == M.q_alt), -1, 0))
    pal = np.array([(a, c) in PAL for a, c in zip(M.q_ref, M.q_alt)])
    M = M.assign(sgn=s)[(s != 0) & (~pal)]
    return M.assign(b_gwas_alt=M.sgn * M.beta)

# ---- 1. GTEx v8, four tissues, matched by rsID
rows = []
for t in ["spinal_cord", "nerve_tibial", "muscle", "blood"]:
    q = pd.read_csv(DATA / f"GTEx_{t}_ALS_candidates.tsv", sep="\t",
                    usecols=["molecular_trait_id", "chromosome", "position", "ref", "alt", "pvalue", "beta", "se", "rsid"])
    q = q.rename(columns={"beta": "b_q", "se": "se_q", "pvalue": "p_q", "chromosome": "chr38", "position": "pos38", "ref": "q_ref", "alt": "q_alt"})
    q["gene"] = q.molecular_trait_id.map(SYM)
    for g, E in q.groupby("gene"):
        M = align(E[~E.rsid.duplicated(keep=False)].merge(gw_rs, on="rsid"))
        if len(M) < 50: continue
        pp = coloc(labf(M.b_gwas_alt.values, M.standard_error.values, 0.2**2), labf(M.b_q.values, M.se_q.values, 0.15**2))
        top = M.loc[M.p_q.idxmin()]; b, p = smr(top.b_q, top.se_q, top.b_gwas_alt, top.standard_error)
        rows.append(dict(tissue=t, gene=g, locus=LEADS[lead_of(int(top.chr38), int(top.pos38))][2], n=len(M), PP_H3=pp[3], PP_H4=pp[4],
                         top_eqtl=top.rsid, top_eqtl_p=top.p_q, gwas_p_at_top=top.p_value, b_smr=b, p_smr=p))
G = pd.DataFrame(rows); G["p_smr_bonf"] = np.minimum(G.p_smr * len(G), 1)
G.to_csv(OUT / "ALS_coloc_SMR_GTEx_v8_full_4tissues.csv", index=False)

# ---- 2. NYGC spinal cord (no alleles in file: GRCh38->GRCh37 by per-locus lead-SNP offset; coloc and SMR p are sign-free)
def nygc(fname):
    eq = pd.read_csv(DATA / fname, sep="\t")
    eq["gene"] = eq.phenotype_id.str.split(".").str[0].map(SYM); eq["chrn"] = eq["chr"].str.replace("chr", "").astype(int)
    eq["lead"] = [lead_of(c, p) for c, p in zip(eq.chrn, eq.pos)]; eq = eq.dropna(subset=["lead", "gene"])
    eq["pos37"] = eq.pos - eq.lead.map(OFF)
    out = []
    for (lead, g), E in eq.groupby(["lead", "gene"]):
        M = E[~E.duplicated(["chrn", "pos37"], keep=False)].merge(gw_pos, left_on=["chrn", "pos37"], right_on=["chromosome", "base_pair_location"])
        if len(M) < 50: continue
        pp = coloc(labf(M.beta.values, M.standard_error.values, 0.2**2), labf(M.slope.values, M.slope_se.values, 0.15**2))
        top = M.loc[M.pval_nominal.idxmin()]; _, p = smr(top.slope, top.slope_se, top.beta, top.standard_error)
        out.append(dict(gene=g, locus=LEADS[lead][2], n=len(M), PP_H3=pp[3], PP_H4=pp[4], top_variant=top.rsid, top_eqtl_p=top.pval_nominal, p_smr=p))
    R = pd.DataFrame(out); R["p_smr_bonf"] = np.minimum(R.p_smr * len(R), 1); return R
N = nygc("CervicalSpinalCord_eQTL_ALS_candidate_genes.tsv"); N.to_csv(OUT / "ALS_coloc_SMR_NYGC_cervical.csv", index=False)
L = nygc("LumbarSpinalCord_eQTL_ALS_candidate_genes.tsv"); L.to_csv(OUT / "ALS_coloc_SMR_NYGC_lumbar.csv", index=False)

# ---- 3. ALS vs FinnGen R12 traits
tr = []
for ep, W in [("I9_HYPTENS", 0.2**2), ("BMI_IRN", 0.15**2)]:
    f = pd.read_csv(DATA / f"FinnGen_R12_{ep}_ALS_loci.tsv", sep="\t").rename(columns={"#chrom": "chrom"})
    f = f[f.rsids.notna() & ~f.rsids.astype(str).str.contains(",")].rename(columns={"rsids": "rsid", "beta": "b_t", "sebeta": "se_t", "pval": "p_t", "ref": "q_ref", "alt": "q_alt"})
    f = f[~f.rsid.duplicated(keep=False)]
    for rs, (c, p, lab) in LEADS.items():
        M = align(f[(f.chrom == c) & ((f.pos - p).abs() <= 1_000_000)].merge(gw_rs, on="rsid"))
        if len(M) < 50: continue
        pp = coloc(labf(M.b_gwas_alt.values, M.standard_error.values, 0.2**2), labf(M.b_t.values, M.se_t.values, W))
        tr.append(dict(trait=ep, locus=lab, n=len(M), PP_H3=pp[3], PP_H4=pp[4], trait_top=M.loc[M.p_t.idxmin()].rsid))
pd.DataFrame(tr).to_csv(OUT / "ALS_trait_coloc_FinnGen_R12.csv", index=False)

# ---- 4. Fig 3 heatmap
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 9, "xtick.labelsize": 7, "ytick.labelsize": 8, "savefig.dpi": 400, "savefig.bbox": "tight"})
order = ["C9orf72", "MOBP", "G2E3", "TBK1", "SLC9A8", "SCFD1", "ERGIC1", "UNC13A", "SOD1", "KIF5A"]
cols = [("spinal_cord", "Spinal cord"), ("nerve_tibial", "Tibial nerve"), ("muscle", "Skeletal\nmuscle"), ("blood", "Whole\nblood")]
V = np.full((len(order), 5), np.nan); S = np.zeros_like(V, bool)
for i, g in enumerate(order):
    for j, (t, _) in enumerate(cols):
        r = G[(G.gene == g) & (G.tissue == t)]
        if len(r): V[i, j] = r.PP_H4.iloc[0]; S[i, j] = (r.PP_H4.iloc[0] > 0.8) & (r.p_smr_bonf.iloc[0] < 0.05)
    r = N[N.gene == g]
    if len(r): V[i, 4] = r.PP_H4.iloc[0]; S[i, 4] = (r.PP_H4.iloc[0] > 0.8) & (r.p_smr_bonf.iloc[0] < 0.05)
fig, ax = plt.subplots(figsize=(7.2, 4.4))
cm = plt.get_cmap("Blues").copy(); cm.set_bad("white")
im = ax.imshow(np.ma.masked_invalid(V), cmap=cm, vmin=0, vmax=1, aspect="auto")
for i in range(len(order)):
    for j in range(5):
        v = V[i, j]
        ax.text(j, i, "n.t." if np.isnan(v) else f"{v:.2f}" + ("*" if S[i, j] else ""), ha="center", va="center", fontsize=7,
                color="0.45" if np.isnan(v) else ("white" if v > 0.6 else "0.15"), fontweight="bold" if v > 0.8 else "normal")
ax.set_xticks(range(5)); ax.set_xticklabels([c for _, c in cols] + ["Spinal cord\n(ALS patients)"])
ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontstyle="italic")
ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
ax.axvline(3.5, color="0.3", lw=1.0); ax.xaxis.tick_top()
ax.text(1.5, len(order) + 0.3, "GTEx v8 (non-ALS donors)", ha="center", va="top", fontsize=8, color="0.3")
ax.text(4, len(order) + 0.3, "NYGC", ha="center", va="top", fontsize=8, color="0.3")
ax.set_ylim(len(order) + 0.25, -0.5)
for y in (0.5, 2.5, 3.5, 6.5): ax.axhline(y, color="white", lw=2)
ax.set_title("ALS risk genes share causal variants with eQTLs in different parts of the motor unit", pad=34, loc="left")
cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02); cb.set_label("Colocalization posterior (PP.H4)"); cb.set_ticks([0, 0.5, 0.8, 1.0])
fig.savefig(OUT / "Fig3_ALS_motor_unit_coloc_heatmap.png"); plt.close(fig)
print("done:", sorted(p.name for p in OUT.iterdir()))
