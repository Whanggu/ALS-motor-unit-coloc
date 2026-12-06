import struct, zlib, gzip, os, ssl, time, urllib.request
ca = os.path.expanduser("~/macos_ca.pem")
ctx = ssl.create_default_context(cafile=ca) if os.path.exists(ca) else ssl.create_default_context()
op = urllib.request.build_opener(urllib.request.ProxyHandler({}), urllib.request.HTTPSHandler(context=ctx))
def get(url, a=None, b=None):
    for i in range(6):
        try:
            h = {"Range": f"bytes={a}-{b-1}"} if a is not None else {}
            return op.open(urllib.request.Request(url, headers=h), timeout=120).read()
        except Exception as e:
            print("   retry", i+1, type(e).__name__, str(e)[:70], flush=True); time.sleep(15)
    raise RuntimeError("download failed")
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
regs = ["9:26563870-28563870","3:38467477-40467477","5:150031274-152031274","5:171927728-173927728",
        "12:56581917-58581917","12:63483273-65483273","14:29575975-31575975","19:16641880-18641880",
        "20:48822224-50822224","21:30667290-32667290","21:43333234-45333234"]
def grab(url, out, local_tbi=None):
    if os.path.exists(out + ".done"): print(out, "already done"); return
    tbi = open(local_tbi, "rb").read() if local_tbi and os.path.exists(local_tbi) else get(url + ".tbi")
    refs, cs, cb = read_tbi(tbi)
    header = inflate(get(url, 0, 200000)).split(b"\n")[0].decode()
    n = 0
    with open(out, "w") as o:
        o.write(header + "\n")
        for r in regs:
            c, (beg, end) = r.split(":")[0], map(int, r.split(":")[1].split("-"))
            key = c if c in refs else "chr" + c
            ioff = refs[key]; w0, w1 = beg >> 14, (end >> 14) + 1
            start = ioff[min(w0, len(ioff)-1)] >> 16
            stop = (ioff[w1] >> 16) + 70000 if w1 < len(ioff) else start + 50_000_000
            k = 0
            for ln in inflate(get(url, start, stop)).split(b"\n"):
                f = ln.split(b"\t")
                if len(f) < max(cs, cb) or f[0].startswith(b"#"): continue
                try: pos = int(f[cb-1])
                except ValueError: continue
                if f[cs-1].decode().replace("chr", "") == c and beg <= pos <= end:
                    o.write(ln.decode() + "\n"); k += 1
            n += k; print(f"  {out} {r}: {k} rows ({(stop-start)/1e6:.1f} MB)", flush=True)
    open(out + ".done", "w").close(); print("==", out, n, "rows", flush=True)
G = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015"
for D, name in [("QTD000201","spinal_cord"),("QTD000281","muscle"),("QTD000286","nerve_tibial"),("QTD000356","blood")]:
    grab(f"{G}/{D}/{D}.all.tsv.gz", f"GTEx_{name}_ALS_loci.tsv", f"{D}.all.tsv.gz.tbi")
for ep in ["I9_HYPTENS", "BMI_IRN"]:
    for rel in ["12", "13"]:
        try:
            grab(f"https://storage.googleapis.com/finngen-public-data-r{rel}/summary_stats/release/finngen_R{rel}_{ep}.gz", f"FinnGen_R{rel}_{ep}_ALS_loci.tsv"); break
        except Exception as e:
            print(f"R{rel} {ep} not available:", str(e)[:80], flush=True)
