"""Revision downloads for the ALS motor-unit colocalization study (run on the Mac).

Fetches, for the 11 ALS lead-locus windows, only the needed byte ranges of public files:
  1. GTEx v8 eQTL (eQTL Catalogue) for ALL genes in the windows, 4 tissues
  2. NYGC ALS Consortium cervical and lumbar spinal cord eQTL for ALL genes (Zenodo 5248758)
  3. FinnGen R12 regional statistics for 4 further PheWAS endpoints
  4. 1000 Genomes phase 3 EUR genotypes (GRCh37) for the 6 colocalizing loci -> LD reference
Outputs go to ../data_revision/. Each step writes a .done marker, so the script can be re-run
after an interruption and continues where it stopped.
Usage:  cd "<project>/scripts" && python3 ALS_revision_fetch.py
"""
import struct, zlib, gzip, os, ssl, sys, time, json, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "data_revision"); os.makedirs(OUT, exist_ok=True)
CA = os.path.expanduser("~/macos_ca.pem")
ctx = ssl.create_default_context(cafile=CA) if os.path.exists(CA) else ssl.create_default_context()
OP = urllib.request.build_opener(urllib.request.ProxyHandler({}), urllib.request.HTTPSHandler(context=ctx))

def get(url, a=None, b=None, tries=10):
    for i in range(tries):
        try:
            h = {"Range": f"bytes={a}-{b-1}"} if a is not None else {}
            r = OP.open(urllib.request.Request(url, headers=h), timeout=180)
            if a is not None and r.status != 206:
                r.close(); raise RuntimeError(f"server ignored the byte range (HTTP {r.status}) for {url}")
            d = r.read(); time.sleep(0.5); return d
        except Exception as e:
            w = min(20 * (i + 1), 120)
            print(f"   retry {i+1} {type(e).__name__} {str(e)[:60]} (wait {w}s)", flush=True); time.sleep(w)
    raise RuntimeError("download failed: " + url)

def read_tbi(data):
    d = gzip.decompress(data); p = 4
    n_ref, fmt, cs, cb, ce, meta, skip, l_nm = struct.unpack_from("<8i", d, p); p += 32
    names = d[p:p+l_nm].split(b"\0")[:-1]; p += l_nm; refs = {}
    for name in names:
        (n_bin,) = struct.unpack_from("<i", d, p); p += 4
        for _ in range(n_bin):
            b, n_chunk = struct.unpack_from("<Ii", d, p); p += 8 + 16*n_chunk
        (n_intv,) = struct.unpack_from("<i", d, p); p += 4
        refs[name.decode()] = list(struct.unpack_from("<%dQ" % n_intv, d, p)); p += 8*n_intv
    return refs, cs, cb

def inflate(buf):
    out = []; p = 0
    while p + 18 <= len(buf) and buf[p:p+2] == b"\x1f\x8b":
        bsize = struct.unpack_from("<H", buf, p+16)[0] + 1
        if p + bsize > len(buf): break
        out.append(zlib.decompress(buf[p+18:p+bsize-8], -15)); p += bsize
    return b"".join(out)

STEP = 8_000_000

def region_lines(url, refs, cs, cb, c, beg, end):
    """yield raw lines of a tabix-indexed bgzip file overlapping chrom c, beg..end"""
    key = c if c in refs else ("chr" + c if "chr" + c in refs else c.replace("chr", ""))
    ioff = refs[key]; w0, w1 = beg >> 14, (end >> 14) + 1
    voff = ioff[min(w0, len(ioff)-1)]; start, uoff = voff >> 16, voff & 0xFFFF
    stop = (ioff[w1] >> 16) + 70000 if w1 < len(ioff) else start + 60_000_000
    step = STEP; pos = start; tail = b""; first = True
    while pos < stop:
        buf = get(url, pos, min(pos + step + 70000, stop))
        # consume only whole BGZF blocks that start before pos+step
        p = 0; chunks = []
        while p + 18 <= len(buf) and buf[p:p+2] == b"\x1f\x8b" and p < step:
            bs = struct.unpack_from("<H", buf, p+16)[0] + 1
            if p + bs > len(buf): break
            chunks.append(zlib.decompress(buf[p+18:p+bs-8], -15)); p += bs
        if p == 0:
            print("   WARNING: no BGZF block at offset", pos, "- first bytes:", buf[:120], flush=True); break
        text = tail + b"".join(chunks)
        if first: text = text[uoff:]; first = False
        lines = text.split(b"\n"); tail = lines.pop()
        last_pos = None
        for ln in lines:
            if not ln or ln.startswith(b"#"): continue
            f = ln.split(b"\t", max(cs, cb))
            try: q = int(f[cb-1])
            except (ValueError, IndexError): continue
            if f[cs-1].decode().replace("chr", "") != c.replace("chr", ""): continue
            last_pos = q
            if beg <= q <= end: yield ln
        pos += p
        if last_pos is not None and last_pos > end: break

def header_line(url, prefix=None):
    txt = inflate(get(url, 0, 600000))
    for ln in txt.split(b"\n"):
        if prefix is None: return ln.decode()
        if ln.startswith(prefix): return ln.decode()
    raise RuntimeError("header not found in first 600 kB: " + url)

REG38 = {"C9orf72": ("9", 26563870, 28563870), "MOBP": ("3", 38467477, 40467477), "TNIP1": ("5", 150031274, 152031274),
         "ERGIC1": ("5", 171927728, 173927728), "KIF5A": ("12", 56581917, 58581917), "TBK1": ("12", 63483273, 65483273),
         "SCFD1": ("14", 29575975, 31575975), "UNC13A": ("19", 16641880, 18641880), "SLC9A8": ("20", 48822224, 50822224),
         "SOD1": ("21", 30667290, 32667290), "CFAP410": ("21", 43333234, 45333234)}
LEAD37 = {"C9orf72": ("9", 27563868), "MOBP": ("3", 39508968), "ERGIC1": ("5", 172354731),
          "TBK1": ("12", 64877053), "SCFD1": ("14", 31045181), "SLC9A8": ("20", 48438761)}

def grab_regions(url, out, regions, chr_prefix=""):
    path = os.path.join(OUT, out)
    if os.path.exists(path + ".done"): print(out, "already done"); return
    refs, cs, cb = read_tbi(get(url + ".tbi"))
    hdr = header_line(url); n = 0
    with open(path, "w") as o:
        o.write(hdr + "\n")
        for name, (c, beg, end) in regions.items():
            k = 0
            for ln in region_lines(url, refs, cs, cb, chr_prefix + c, beg, end):
                o.write(ln.decode() + "\n"); k += 1
            n += k; print(f"  {out} {name} {c}:{beg}-{end}: {k} rows", flush=True)
    open(path + ".done", "w").close(); print("==", out, n, "rows", flush=True)

def step_gtex():
    G = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015"
    for D, name in [("QTD000201", "spinal_cord"), ("QTD000281", "muscle"), ("QTD000286", "nerve_tibial"), ("QTD000356", "blood")]:
        grab_regions(f"{G}/{D}/{D}.all.tsv.gz", f"GTEx_{name}_allgenes.tsv", REG38)

def step_finngen():
    for ep in ["H7_GLAUCOMA_NTG", "FG_CVD", "I9_HYPTENSESS", "KRA_PSY_DEMENTIA_EXMORE"]:
        url = f"https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_{ep}.gz"
        try: grab_regions(url, f"FinnGen_R12_{ep}_ALS_loci.tsv", REG38)
        except Exception as e: print("FinnGen", ep, "failed:", str(e)[:100], flush=True)

def step_nygc():
    meta = json.loads(get("https://zenodo.org/api/records/5248758"))
    files = {f["key"]: f["links"]["self"] for f in meta["files"]}
    print("Zenodo files:", ", ".join(sorted(files)), flush=True)
    for tissue in ["Cervical", "Lumbar"]:
        out = f"NYGC_{tissue}SpinalCord_eQTL_allgenes.tsv"
        cand = [k for k in files if k.startswith(tissue) and "expression" in k and "gene" in k and "nominal" in k and k.endswith(".tsv.gz")]
        if not cand: print("no file for", tissue, flush=True); continue
        k = cand[0]; url = f"https://zenodo.org/records/5248758/files/{k}?download=1"
        tbi = [x for x in files if x == k + ".tbi"]
        print(tissue, "->", k, "(tbi on Zenodo)" if tbi else "(no tbi: using ALS_lumbar_fetch bisection)", flush=True)
        if tbi:
            regs = {n: ("chr" + c, b, e) for n, (c, b, e) in REG38.items()}
            path = os.path.join(OUT, out)
            if os.path.exists(path + ".done"): print(out, "already done"); continue
            refs, cs, cb = read_tbi(get(f"https://zenodo.org/records/5248758/files/{tbi[0]}?download=1"))
            hdr = header_line(url); n = 0
            with open(path, "w") as o:
                o.write(hdr + "\n")
                for name, (c, b, e) in regs.items():
                    kk = 0
                    for ln in region_lines(url, refs, cs, cb, c, b, e): o.write(ln.decode() + "\n"); kk += 1
                    n += kk; print(f"  {out} {name}: {kk} rows", flush=True)
            open(path + ".done", "w").close()
        else:
            sys.path.insert(0, HERE); import ALS_lumbar_fetch as L
            regs = [f"chr{c}:{b}-{e}" for c, b, e in REG38.values()]
            path = os.path.join(OUT, out)
            if os.path.exists(path + ".done"): print(out, "already done"); continue
            L.run(url, regs, path, n_probe=96); open(path + ".done", "w").close()

def step_1000g():
    base = os.environ.get("KG_BASE", "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502")
    pan = os.path.join(OUT, "1000G_panel.txt")
    if not os.path.exists(pan): open(pan, "wb").write(get(base + "/integrated_call_samples_v3.20130502.ALL.panel"))
    eur = {l.split("\t")[0] for l in open(pan) if "\tEUR\t" in l}
    gw = os.path.join(HERE, "..", "data_extracted", "ALS_sumstats_EUR_leadloci_1Mb.txt")
    keep = set(); bypos = {}
    for l in open(gw):
        if not l.startswith("rs"): continue
        x = l.rstrip("\n").split("\t")  # rsid, chromosome, base_pair_location (GRCh37), effect_allele, other_allele, ...
        keep.add(x[0]); bypos[(x[1], x[2])] = (x[0], {x[3].upper(), x[4].upper()})
    print("EUR samples:", len(eur), "GWAS rsIDs:", len(keep), flush=True)
    for name, (c, p) in LEAD37.items():
        out = os.path.join(OUT, f"LD_1000G_EUR_{name}.tsv")
        if os.path.exists(out + ".done") and os.path.getsize(out) > 1000: print(out, "already done"); continue
        url = f"{base}/ALL.chr{c}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
        refs, cs, cb = read_tbi(get(url + ".tbi"))
        cols = header_line(url, b"#CHROM").split("\t"); idx = [i for i, s in enumerate(cols) if s in eur]
        k = 0
        with open(out, "w") as o:
            o.write("rsid\tpos37\tref\talt\tgenotypes_EUR(" + str(len(idx)) + ")\n")
            nread = 0; why = {"id": 0, "allele": 0, "gt": 0}
            for ln in region_lines(url, refs, cs, cb, c, p - 1_000_000, p + 1_000_000):
                nread += 1; f = ln.decode().split("\t")
                if nread <= 2: print("   example line:", f[:9], "n_fields", len(f), "n_header", len(cols), flush=True)
                ids = [x for x in f[2].split(";") if x.startswith("rs")]
                rid = next((x for x in ids if x in keep), None)
                if rid is None:   # 1000G release without rsIDs: match by GRCh37 position and alleles
                    hit = bypos.get((c, f[1]))
                    if hit and hit[1] == {f[3], f[4]}: rid = hit[0]
                if rid is None: why["id"] += 1; continue
                if len(f[3]) != 1 or len(f[4]) != 1: why["allele"] += 1; continue
                try: g = "".join(str(int(f[i][0]) + int(f[i][2])) for i in idx)
                except (ValueError, IndexError): why["gt"] += 1; continue
                f[2] = rid
                o.write(f"{f[2]}\t{f[1]}\t{f[3]}\t{f[4]}\t{g}\n"); k += 1
            print(f"   {name}: VCF lines read {nread}, kept {k}, dropped {why}", flush=True)
        if k > 0: open(out + ".done", "w").close()
        print(f"== LD {name}: {k} SNPs", flush=True)

if __name__ == "__main__":
    steps = sys.argv[1:] or ["gtex", "finngen", "1000g", "nygc"]
    for s in steps:
        print("#### step", s, flush=True)
        {"gtex": step_gtex, "finngen": step_finngen, "1000g": step_1000g, "nygc": step_nygc}[s]()
    print("#### ALL DONE", flush=True)
