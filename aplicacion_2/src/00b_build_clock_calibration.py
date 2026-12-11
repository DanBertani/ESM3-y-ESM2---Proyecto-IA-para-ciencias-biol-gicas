#!/usr/bin/env python3
"""
Construye data/clock_calibration.csv (species_a, species_b, mya, identity) para el reloj evolutivo (05_clock.py).

ETAPAS (se pueden correr por separado):
  python src/00b_build_clock_calibration.py fetch                 # 1) FPs de antozoos desde UniProt -> 1 FP por especie
  python src/00b_build_clock_calibration.py times                 # 2) MYA por pares desde la API de TimeTree
  python src/00b_build_clock_calibration.py times --newick x.nwk  # 2-alt) MYA desde un Newick descargado a mano de timetree.org
  python src/00b_build_clock_calibration.py build                 # 3) identidades + tabla final
  python src/00b_build_clock_calibration.py all                   # 1+2+3 (usa la API)

Decisiones metodológicas (propias, no del artículo; decláralas en tu reporte):
  * Familia: InterPro IPR011584 (GFP-related; incluye FPs y cromoproteínas) en Anthozoa (NCBI taxid 6101).
    Se evita IPR009017 porque agrupa también proteínas que no son FP (p. ej., dominio G2 de nidogen).
  * Hay VARIOS parálogos de FP por especie (hay 3 linajes parálogos mayores en corales). Comparar parálogos distintos
    entre especies mide una duplicación génica, no la divergencia de especies. Heurística: de cada especie se elige la FP
    más parecida a tu RFP de referencia (aproxima ortología). Revísalo a mano (ver README del paso).
  * TimeTree solo conoce nombres binomiales (sin 'sp.'): se filtran.
"""
import argparse, csv, itertools, json, re, sys, time, urllib.parse, urllib.request, urllib.error
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import align, read_fasta, AA

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
UA = {"User-Agent": "esm3-rfp-student-project/1.0"}
AAS = set(AA)
TT_BASE = "https://timetree.temple.edu/api"

def http(url, timeout=90, tries=3):
    err = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            err = e; time.sleep(2 * (k + 1))
    raise RuntimeError(f"{url} -> {err}")

# ------------------------------------------------------------------ identidad simétrica
def pair_identity(a, b):
    A, B = align(a, b)
    m = sum(x == y and x != "-" for x, y in zip(A, B))
    return m / ((len(a) + len(b)) / 2)

# ------------------------------------------------------------------ Etapa 1: UniProt
def parse_uniprot_tsv(text):
    rows = []
    for i, line in enumerate(text.splitlines()):
        if i == 0 or not line.strip(): continue
        c = line.split("\t")
        if len(c) < 6: continue
        rows.append(dict(acc=c[0], organism=c[1], taxid=c[2], length=int(c[3]), seq=c[4].upper(), name=c[5]))
    return rows

def fetch_uniprot(min_len, max_len):
    fields = "accession,organism_name,organism_id,length,sequence,protein_name"
    for fam in ("xref:interpro-IPR011584", "xref:pfam-PF01353"):       # el 2.º es respaldo
        q = f"({fam}) AND (taxonomy_id:6101) AND (length:[{min_len} TO {max_len}])"
        url = "https://rest.uniprot.org/uniprotkb/stream?" + urllib.parse.urlencode({"query": q, "format": "tsv", "fields": fields})
        rows = parse_uniprot_tsv(http(url, timeout=180))
        print(f"  UniProt [{fam}]: {len(rows)} secuencias")
        if rows: return rows
    return []

def clean_organism(o):
    """'Entacmaea quadricolor (Bubble-tip anemone)' -> 'Entacmaea quadricolor'. Devuelve None si no es binomial."""
    o = re.sub(r"\s*\(.*?\)", "", o).strip()
    return o if re.fullmatch(r"[A-Z][a-z]+ [a-z]+", o) else None

def select_species(rows, ref_seq, max_species, min_ref_identity):
    best = {}
    for r in rows:
        nm = clean_organism(r["organism"])
        if not nm or set(r["seq"]) - AAS: continue
        idn = pair_identity(r["seq"], ref_seq)
        if idn < min_ref_identity: continue
        cur = best.get(nm)
        if cur is None or idn > cur["ref_identity"]:
            best[nm] = dict(species=nm, taxid=r["taxid"], acc=r["acc"], protein=r["name"], seq=r["seq"], ref_identity=round(idn, 4))
    out = sorted(best.values(), key=lambda d: -d["ref_identity"])[:max_species]
    return out

def stage_fetch(a):
    ref = next(iter(read_fasta(DATA / "reference_rfp.fasta").values()))
    rows = fetch_uniprot(a.min_len, a.max_len)
    if not rows: sys.exit("UniProt no devolvió nada. Ver pasos manuales (A) del mensaje.")
    sp = select_species(rows, ref, a.max_species, a.min_ref_identity)
    with open(DATA / "clock_species.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["species", "taxid", "acc", "protein", "ref_identity", "seq"]); w.writeheader(); w.writerows(sp)
    (DATA / "clock_species_names.txt").write_text("\n".join(s["species"] for s in sp) + "\n")
    print(f"  {len(sp)} especies binomiales seleccionadas (1 FP por especie):")
    for s in sp: print(f"   {s['species']:<32} {s['acc']:<10} id_ref={s['ref_identity']:.2f}  {s['protein'][:50]}")
    if len(sp) < 6: print("  AVISO: <6 especies; el artículo usó 6 FPs de antozoos. Baja --min-ref-identity o añade especies a mano.")

# ------------------------------------------------------------------ Etapa 2: TimeTree
def parse_age(text):
    """Extrae la edad (MYA) de la respuesta de /pairwise: número simple, JSON o CSV de una fila."""
    t = text.strip()
    if not t: return None
    try: return float(t)
    except ValueError: pass
    try:
        obj = json.loads(t)
        def walk(o):
            if isinstance(o, dict):
                for k in ("adjusted_age", "age", "precomputed_age", "median_age", "sources_median_age"):
                    if k in o and isinstance(o[k], (int, float)): return float(o[k])
                for v in o.values():
                    r = walk(v)
                    if r is not None: return r
            elif isinstance(o, list):
                for v in o:
                    r = walk(v)
                    if r is not None: return r
        r = walk(obj)
        if r is not None: return r
    except json.JSONDecodeError:
        pass
    lines = [l for l in t.splitlines() if l.strip()]
    if len(lines) >= 2:
        sep = "\t" if "\t" in lines[0] else ","
        hdr = [h.strip().strip('"').lower() for h in lines[0].split(sep)]; val = [v.strip().strip('"') for v in lines[1].split(sep)]
        for pref in ("adjusted_age", "age", "precomputed_age", "median_age"):
            for h, v in zip(hdr, val):
                if h == pref:
                    try: return float(v)
                    except ValueError: pass
        for h, v in zip(hdr, val):
            if "age" in h and "ci" not in h:
                try: return float(v)
                except ValueError: pass
    return None

def timetree_pair(ta, tb, cache, verbose):
    k = f"{ta}-{tb}"
    if k in cache: return cache[k]
    age = None
    for suffix in ("/age", ""):                                         # variante documentada '/age' y CSV por defecto
        try:
            txt = http(f"{TT_BASE}/pairwise/{ta}/{tb}{suffix}", timeout=60, tries=2)
            if verbose: print(f"    [diagnóstico] /pairwise/{ta}/{tb}{suffix} -> {txt[:200]!r}")
            age = parse_age(txt)
            if age is not None: break
        except RuntimeError as e:
            if verbose: print("    [diagnóstico]", e)
    cache[k] = age
    return age

# --- Newick (respaldo manual)
def parse_newick(s):
    s = s.strip().rstrip(";"); pos = 0
    def parse():
        nonlocal pos
        node = dict(name=None, length=0.0, children=[])
        if s[pos] == "(":
            pos += 1
            while True:
                node["children"].append(parse())
                if s[pos] == ",": pos += 1; continue
                if s[pos] == ")": pos += 1; break
        m = re.match(r"[^:,();]*", s[pos:]); label = m.group(0); pos += len(label)
        node["name"] = label.strip().strip("'\"").replace("_", " ") or None
        if pos < len(s) and s[pos] == ":":
            pos += 1; m = re.match(r"[0-9.eE+\-]+", s[pos:]); node["length"] = float(m.group(0)); pos += len(m.group(0))
        return node
    return parse()

def newick_pair_ages(tree):
    """Edad del MRCA para cada par de puntas = promedio de la distancia punta->MRCA (≈ altura del nodo si es ultramétrico)."""
    def tips(n, d=0.0):
        if not n["children"]: return {n["name"]: d}
        out = {}
        for c in n["children"]:
            for k, v in tips(c, d + c["length"]).items(): out[k] = v
        return out
    ages = {}
    def rec(n):
        if not n["children"]: return {n["name"]: 0.0}
        sub = []
        for c in n["children"]:
            t = {k: v + c["length"] for k, v in rec(c).items()}; sub.append(t)
        for i, j in itertools.combinations(range(len(sub)), 2):
            for a, da in sub[i].items():
                for b, db in sub[j].items():
                    ages[frozenset((a, b))] = (da + db) / 2
        merged = {}
        for t in sub: merged.update(t)
        return merged
    rec(tree); return ages

def stage_times(a):
    sp = list(csv.DictReader(open(DATA / "clock_species.csv")))
    ages = {}
    if a.newick:
        pa = newick_pair_ages(parse_newick(Path(a.newick).read_text()))
        for x, y in itertools.combinations(sp, 2):
            v = pa.get(frozenset((x["species"], y["species"])))
            if v is not None: ages[f"{x['taxid']}-{y['taxid']}"] = v
        missing = [s["species"] for s in sp if not any(s["species"] in k for k in pa)]
        if missing: print("  Especies ausentes en el Newick:", missing)
    else:
        cache_f = DATA / "timetree_cache.json"; cache = json.loads(cache_f.read_text()) if cache_f.exists() else {}
        pairs = list(itertools.combinations(sp, 2)); print(f"  Consultando TimeTree: {len(pairs)} pares (con caché) ...")
        for n, (x, y) in enumerate(pairs):
            v = timetree_pair(x["taxid"], y["taxid"], cache, verbose=(n < 2))
            if v is not None: ages[f"{x['taxid']}-{y['taxid']}"] = v
            if n % 20 == 0: cache_f.write_text(json.dumps(cache))
            time.sleep(0.4)
        cache_f.write_text(json.dumps(cache))
    (DATA / "clock_ages.json").write_text(json.dumps(ages))
    print(f"  Pares con edad: {len(ages)}")
    if not ages: print("  NINGUNO. Usa el plan B manual (Newick de 'Build a Timetree' en timetree.org) con  times --newick archivo.nwk")

# ------------------------------------------------------------------ Etapa 3
def stage_build(a):
    sp = list(csv.DictReader(open(DATA / "clock_species.csv"))); ages = json.loads((DATA / "clock_ages.json").read_text())
    rows = []
    for x, y in itertools.combinations(sp, 2):
        mya = ages.get(f"{x['taxid']}-{y['taxid']}")
        if mya is None or mya <= 0: continue
        rows.append(dict(species_a=x["species"], species_b=y["species"], mya=round(mya, 2),
                         identity=round(pair_identity(x["seq"], y["seq"]), 4), acc_a=x["acc"], acc_b=y["acc"]))
    with open(DATA / "clock_calibration.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["species_a", "species_b", "mya", "identity", "acc_a", "acc_b"]); w.writeheader(); w.writerows(rows)
    print(f"  clock_calibration.csv: {len(rows)} pares")
    if len(rows) < 6: print("  AVISO: pocos pares; el IC del reloj será muy ancho.")
    if len(rows) >= 3:
        import numpy as np
        from scipy.stats import spearmanr
        r = spearmanr([x["mya"] for x in rows], [x["identity"] for x in rows])[0]
        print(f"  Spearman(identidad, MYA) = {r:.2f}  (esperado NEGATIVO; si ~0 o positivo, revisa ortología de las FPs)")
        mya = np.array([x["mya"] for x in rows]); print(f"  Rango MYA: {mya.min():.0f}–{mya.max():.0f}; mira el gráfico: si la identidad se aplana a MYA altos, el ajuste lineal no es válido allí.")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("stage", choices=["fetch", "times", "build", "all"])
    ap.add_argument("--max-species", type=int, default=25); ap.add_argument("--min-ref-identity", type=float, default=0.35)
    ap.add_argument("--min-len", type=int, default=200); ap.add_argument("--max-len", type=int, default=260)
    ap.add_argument("--newick", default=None)
    a = ap.parse_args(); DATA.mkdir(exist_ok=True)
    if a.stage in ("fetch", "all"): print("[1] FPs de antozoos (UniProt)"); stage_fetch(a)
    if a.stage in ("times", "all"): print("[2] Tiempos de divergencia (TimeTree)"); stage_times(a)
    if a.stage in ("build", "all"): print("[3] Tabla final"); stage_build(a)
