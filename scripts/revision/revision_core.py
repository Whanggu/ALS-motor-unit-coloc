"""Shared functions for the revision analyses: coloc ABF, SMR and SNP-level harmonisation of GTEx eQTL with the ALS GWAS.

Usage: exec(open("revision_core.py").read()) at the top of an analysis script.
Set ALS_CACHE to the folder holding the extracted inputs (gene_ids.json, als_eur_leadloci_1Mb.tsv)
and ALS_DATA to the project folder that contains data_revision/ (output of ALS_revision_fetch.py).
"""
import os, json, glob as _glob, numpy as np, pandas as pd
from scipy import stats
from scipy.special import logsumexp
C = os.environ.get("ALS_CACHE", "../../data_extracted") + "/"
U = os.environ.get("ALS_DATA", "../..") + "/"
os.makedirs("revision", exist_ok=True)
GENES = json.load(open(C+"gene_ids.json")); SYM = {v: k for k, v in GENES.items()}
LEADS = {"rs2453555":(9,27563870,"C9orf72"),"rs631312":(3,39467477,"MOBP"),"rs10463311":(5,151031274,"TNIP1/GPX3"),
 "rs517339":(5,172927728,"ERGIC1"),"rs113247976":(12,57581917,"KIF5A"),"rs4075094":(12,64483273,"TBK1"),
 "rs229194":(14,30575975,"SCFD1/G2E3"),"rs12608932":(19,17641880,"UNC13A"),"rs17785991":(20,49822224,"SLC9A8"),
 "rs80265967":(21,31667290,"SOD1"),"rs75087725":(21,44333234,"CFAP410")}
PAL = {("A","T"),("T","A"),("C","G"),("G","C")}
def labf(b, se, W):
    V = se**2; z = b/se; r = W/(W+V); return 0.5*(np.log(1-r) + r*z**2)
def coloc(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    s1, s2, s12 = logsumexp(l1), logsumexp(l2), logsumexp(l1+l2)
    h3 = np.log(p1)+np.log(p2)+s1+s2+np.log1p(-np.exp(min(s12-(s1+s2), -1e-12)))
    h = np.array([0, np.log(p1)+s1, np.log(p2)+s2, h3, np.log(p12)+s12]); return np.exp(h-logsumexp(h))
def smr(bx, sx, by, sy):
    zx, zy = bx/sx, by/sy; T = zx**2*zy**2/(zx**2+zy**2); return by/bx, stats.chi2.sf(T,1)
def lead_of(chrom, pos):
    for rs,(c,p,lab) in LEADS.items():
        if c==chrom and abs(pos-p)<=1_000_000: return rs
gw = pd.read_csv(C+"als_eur_leadloci_1Mb.tsv", sep="\t")
gw["ea"], gw["oa"] = gw.effect_allele.str.upper(), gw.other_allele.str.upper()
gw_rs = gw[~gw.rsid.duplicated(keep=False)]
def gtex_pair(E, W2=0.15**2):
    """E: eQTL Catalogue rows for one gene (columns rsid, ref, alt, beta, se, pvalue).
    Returns harmonised merge (GWAS beta aligned to eQTL ALT) and coloc/SMR summary."""
    E = E.rename(columns={"beta":"b_q","se":"se_q","pvalue":"p_q"})
    M = E[~E.rsid.duplicated(keep=False)].merge(gw_rs, on="rsid")
    s = np.where((M.ea==M.alt)&(M.oa==M.ref),1,np.where((M.ea==M.ref)&(M.oa==M.alt),-1,0))
    pal = np.array([(a,c) in PAL for a,c in zip(M.ref,M.alt)])
    M = M.assign(sgn=s)[(s!=0)&~pal]; M = M.assign(b_gwas_alt=M.sgn*M.beta)
    if len(M) < 50: return M, None
    pp = coloc(labf(M.b_gwas_alt.values, M.standard_error.values, 0.2**2), labf(M.b_q.values, M.se_q.values, W2))
    top = M.loc[M.p_q.idxmin()]; b, p = smr(top.b_q, top.se_q, top.b_gwas_alt, top.standard_error)
    return M, dict(n_variants=len(M), PP_H0=pp[0], PP_H1=pp[1], PP_H2=pp[2], PP_H3=pp[3], PP_H4=pp[4],
                   top_eqtl_rsid=top.rsid, top_eqtl_p=top.p_q, z2_eqtl=(top.b_q/top.se_q)**2, b_smr=b, p_smr=p)
