#!/usr/bin/env python3
"""
Paso 0. Descarga TODO lo que se puede automatizar (solo librería estándar de Python; necesita internet):
  1) Estructura (PDB) y secuencia (FASTA) de la RFP de referencia desde RCSB  -> data/reference_rfp.pdb / .fasta
  2) Todas las FPs de FPbase (API REST)                                        -> data/fpbase_raw.json, fpbase_meta.csv, natural_fps.fasta
Uso:   python src/00_download_data.py            (por defecto referencia = 3M22, TagRFP)
       python src/00_download_data.py --pdb 2H5Q (mCherry)
Lo que NO se puede automatizar (ver mensaje final): licencia de ESM3 en Hugging Face y datos del reloj evolutivo.
"""
import argparse, csv, json, re, sys, time, urllib.request, urllib.error
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
UA = {"User-Agent": "esm3-rfp-student-project/1.0"}
AA = set("ACDEFGHIKLMNPQRSTVWY")

def get(url, tries=3, timeout=60):
    err = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
                return r.read().decode("utf-8", errors="replace")
        except (urllib.error.URLError, TimeoutError) as e:
            err = e; time.sleep(2 * (k + 1))
    raise RuntimeError(f"No pude descargar {url}: {err}")

# ----------------------------------------------------------------- RCSB
def parse_fasta_text(text):
    out, name = [], None
    for line in text.splitlines():
        if line.startswith(">"):
            name = line[1:].strip(); out.append([name, ""])
        elif out and line.strip():
            out[-1][1] += line.strip().upper()
    return [(n, s) for n, s in out]

def download_reference(pdb_id):
    pdb_id = pdb_id.upper()
    pdb = get(f"https://files.rcsb.org/download/{pdb_id}.pdb")
    if "ATOM" not in pdb: raise RuntimeError("El archivo PDB descargado no parece válido.")
    (DATA / "reference_rfp.pdb").write_text(pdb)
    ents = parse_fasta_text(get(f"https://www.rcsb.org/fasta/entry/{pdb_id}"))
    if not ents: raise RuntimeError("RCSB no devolvió FASTA.")
    if len(ents) > 1:
        print(f"  AVISO: {pdb_id} tiene {len(ents)} entidades; uso la primera: {ents[0][0]}")
    name, seq = ents[0]
    (DATA / "reference_rfp.fasta").write_text(f">{pdb_id}_ref\n{seq}\n")
    chains = re.findall(r"Chains? ([A-Za-z0-9, ]+?)(?:\[|\||$)", name)
    print(f"  Referencia {pdb_id}: {len(seq)} aa. Cabecera RCSB: {name}")
    print("  -> Pon en config.yaml reference.chain la cadena indicada arriba (normalmente A).")
    return seq

# ----------------------------------------------------------------- FPbase
FIELDS = "name,slug,seq,uniprot,genbank,pdb,states__em_max,states__ex_max"

def fetch_fpbase():
    url = f"https://www.fpbase.org/api/proteins/?format=json&fields={FIELDS}"
    rows, pages = [], 0
    while url and pages < 100:
        data = json.loads(get(url, timeout=120)); pages += 1
        if isinstance(data, list):
            rows += data; break                      # la API devolvió la lista completa
        rows += data.get("results", []); url = data.get("next")   # respuesta paginada
    return rows

def em_max(p):
    vals = [s.get("em_max") for s in (p.get("states") or []) if isinstance(s, dict) and s.get("em_max")]
    return vals[0] if vals else None

def clean_name(s):
    return re.sub(r"[^A-Za-z0-9_.\-]", "_", s or "unnamed")

def build_outputs(rows, ref_seq=None):
    """Devuelve (lista ordenada de (nombre, seq), filas meta). Orden: primero las rojas (em 570-700 nm)."""
    seen, keep, meta = set(), [], []
    for p in rows:
        seq = (p.get("seq") or "").strip().upper()
        if not (100 <= len(seq) <= 400) or set(seq) - AA: continue
        if seq in seen: continue
        seen.add(seq)
        em = em_max(p); red = em is not None and 570 <= em <= 700
        name = clean_name(p.get("name"))
        keep.append((0 if red else 1, name, seq))
        meta.append(dict(name=name, slug=p.get("slug"), em_max=em, is_red=red, uniprot=p.get("uniprot"),
                         genbank=p.get("genbank"), pdb=";".join(p.get("pdb") or []) if isinstance(p.get("pdb"), list) else p.get("pdb"),
                         length=len(seq)))
    keep.sort(key=lambda t: (t[0], t[1]))
    # nombres únicos
    used, fasta = {}, []
    for _, n, s in keep:
        used[n] = used.get(n, 0) + 1
        fasta.append((n if used[n] == 1 else f"{n}_{used[n]}", s))
    return fasta, meta

def download_fpbase():
    rows = fetch_fpbase()
    if not rows: raise RuntimeError("FPbase devolvió 0 proteínas.")
    (DATA / "fpbase_raw.json").write_text(json.dumps(rows))
    fasta, meta = build_outputs(rows)
    (DATA / "natural_fps.fasta").write_text("".join(f">{n}\n{s}\n" for n, s in fasta))
    with open(DATA / "fpbase_meta.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(meta[0])); w.writeheader(); w.writerows(meta)
    n_red = sum(m["is_red"] for m in meta)
    print(f"  FPbase: {len(rows)} registros -> {len(fasta)} secuencias válidas y únicas ({n_red} rojas, listadas primero).")
    if len(fasta) < 50:
        print("  AVISO: muy pocas secuencias; revisa data/fpbase_raw.json (¿cambió el formato de la API?).")

# ----------------------------------------------------------------- main
if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--pdb", default="3M22"); ap.add_argument("--skip-fpbase", action="store_true")
    a = ap.parse_args(); DATA.mkdir(exist_ok=True)
    ok = True
    print("[1/2] Referencia desde RCSB ...")
    try: download_reference(a.pdb)
    except Exception as e: ok = False; print("  ERROR:", e, "\n  Manual: https://www.rcsb.org/structure/" + a.pdb + " -> Download Files -> PDB y FASTA; guarda como data/reference_rfp.pdb/.fasta")
    if not a.skip_fpbase:
        print("[2/2] FPbase ...")
        try: download_fpbase()
        except Exception as e: ok = False; print("  ERROR:", e, "\n  Manual: https://www.fpbase.org/api/ (format=csv) o el paquete `pip install fpbase`.")
    print("\n" + ("LISTO." if ok else "TERMINÓ CON ERRORES (ver arriba).") + """
Pendiente (no automatizable):
  a) Hugging Face: crea cuenta, abre https://huggingface.co/EvolutionaryScale/esm3-sm-open-v1 , acepta la licencia y ejecuta `huggingface-cli login`.
  b) Reloj evolutivo: llena data/clock_calibration.csv (species_a,species_b,mya,identity) con FPs de antozoos + TimeTree.
  c) Siguiente comando:  python src/01_prepare_reference.py""")
