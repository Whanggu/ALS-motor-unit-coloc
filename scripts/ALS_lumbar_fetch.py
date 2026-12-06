import struct, zlib, os, ssl, sys, time, urllib.request, re
CA = os.path.expanduser("~/macos_ca.pem")
ctx = ssl.create_default_context(cafile=CA) if os.path.exists(CA) else ssl.create_default_context()
OP = urllib.request.build_opener(urllib.request.ProxyHandler({}), urllib.request.HTTPSHandler(context=ctx))
def make_get(src):
    if os.path.exists(src):
        size = os.path.getsize(src)
        def get(a, b):
            with open(src, "rb") as f: f.seek(a); return f.read(max(0, min(b, size) - a))
        return get, size
    def get(a, b):
        for i in range(12):
            try:
                r = OP.open(urllib.request.Request(src, headers={"Range": f"bytes={a}-{b-1}"}), timeout=120)
                d = r.read(); time.sleep(1.5); return d
            except Exception as e:
                w = min(30 * (i + 1), 180)
                print("   retry", i+1, type(e).__name__, str(e)[:60], f"(wait {w}s)", flush=True); time.sleep(w)
        raise RuntimeError("range request failed")
    for i in range(12):
        try:
            r = OP.open(urllib.request.Request(src, headers={"Range": "bytes=0-0"}), timeout=120)
            size = int(r.headers["Content-Range"].split("/")[-1]); r.read(); break
        except Exception as e:
            print("   retry size", i+1, str(e)[:60], flush=True); time.sleep(min(30 * (i + 1), 180))
    return get, size
def blocks(buf, start=0):
    """yield (offset, data) of complete BGZF blocks from first valid header at/after start"""
    p = buf.find(b"\x1f\x8b\x08\x04", start)
    while p != -1 and p + 18 <= len(buf):
        if buf[p+12:p+14] == b"BC":
            bs = struct.unpack_from("<H", buf, p+16)[0] + 1
            if p + bs > len(buf): return
            try: d = zlib.decompress(buf[p+18:p+bs-8], -15)
            except zlib.error: p = buf.find(b"\x1f\x8b\x08\x04", p+1); continue
            yield p, d; p += bs
        else: p = buf.find(b"\x1f\x8b\x08\x04", p+1)
def first_key(get, off, CC, PC, span=100000):
    buf = get(off, off + span)
    text = b""; boff = None
    for p, d in blocks(buf):
        if boff is None: boff = off + p
        text += d
        lines = text.split(b"\n")
        for ln in lines[1:-1]:
            f = ln.split(b"\t")
            if len(f) > max(CC, PC):
                try: return boff, f[CC].decode(), int(f[PC])
                except ValueError: pass
    return None

def run(src, regions, out, CC=9, PC=10, n_probe=128):
    get, size = make_get(src)
    print(f"file size {size/1e9:.2f} GB; mapping with {n_probe} probes", flush=True)
    import json
    cache = out + ".probes.json"
    cmap = [tuple(x) for x in json.load(open(cache))] if os.path.exists(cache) else []
    done = {round(b / size * n_probe) for b, _, _ in cmap}
    for i in range(n_probe):
        if i in done: continue
        k = first_key(get, int(size * i / n_probe), CC, PC)
        if k: cmap.append(k); json.dump(cmap, open(cache, "w"))
        if i % 8 == 7: print(f"  probe {i+1}/{n_probe}", flush=True)
    cmap.sort()
    order = []
    for _, c, _ in cmap:
        if c not in order: order.append(c)
    rank = {c: i for i, c in enumerate(order)}
    key = lambda c, p: (rank.get(c, -1), p)
    print("chromosome order:", " ".join(order), flush=True)
    header = None
    for _, d in blocks(get(0, 200000)):
        header = d.split(b"\n")[0].decode(); break
    n_all = 0
    with open(out, "w") as o:
        o.write(header + "\n")
        for reg in regions:
            c, rng = reg.split(":"); beg, end = map(int, rng.split("-"))
            if c not in rank: print("  missing chromosome in map:", c, flush=True); continue
            ts, te = key(c, beg), key(c, end)
            pts = [(0, None)] + [(b, key(cc, pp)) for b, cc, pp in cmap] + [(size, (10**9, 0))]
            lo = max(b for b, k in pts if k is None or k < ts)
            hi = min(b for b, k in pts if k is not None and k > te)
            # refine lower bound
            a, z = lo, min(b for b, k in pts if k is not None and k >= ts) if any(k is not None and k >= ts for b, k in pts) else size
            while z - a > 1_000_000:
                m = (a + z) // 2; r = first_key(get, m, CC, PC)
                if r is None or key(r[1], r[2]) < ts: a = r[0] if r else m
                else: z = m
            start = a
            a2, z2 = max(b for b, k in pts if k is not None and k <= te), hi
            while z2 - a2 > 1_000_000:
                m = (a2 + z2) // 2; r = first_key(get, m, CC, PC)
                if r is None or key(r[1], r[2]) <= te: a2 = r[0] if r else m
                else: z2 = r[0]
            stop = min(z2 + 200000, size)
            buf = get(start, stop); k = 0; text = b"".join(d for _, d in blocks(buf))
            for ln in text.split(b"\n"):
                f = ln.split(b"\t")
                if len(f) > max(CC, PC) and f[CC].decode() == c:
                    try: p = int(f[PC])
                    except ValueError: continue
                    if beg <= p <= end: o.write(ln.decode() + "\n"); k += 1
            n_all += k
            print(f"  {reg}: {k} rows ({(stop-start)/1e6:.1f} MB)", flush=True)
    print("== done", out, n_all, "rows", flush=True)

if __name__ == "__main__":
    F = "LumbarSpinalCord_expression_peer30_gene.cis_qtl_nominal_tabixed.tsv.gz"
    regs = ["chr9:26563870-28563870","chr3:38467477-40467477","chr5:150031274-152031274","chr5:171927728-173927728",
            "chr12:56581917-58581917","chr12:63483273-65483273","chr14:29575975-31575975","chr19:16641880-18641880",
            "chr20:48822224-50822224","chr21:30667290-32667290","chr21:43333234-45333234"]
    run("https://zenodo.org/records/5248758/files/" + F + "?download=1", regs, "LumbarSpinalCord_eQTL_ALS_loci.tsv", n_probe=96)
