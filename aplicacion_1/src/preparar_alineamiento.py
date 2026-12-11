#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Prepara el FASTA alineado de homólogos para esm3_rediseno_enzima_antibiotico.py

Pasos
  1. Extrae la secuencia REF de la cadena del PDB (solo residuos con
     coordenadas) y comprueba que el motivo sea H/D/H.
  2. Lee el FASTA descargado de UniProt y filtra: letras raras, longitud,
     identidad mínima contra REF (misma función) y redundancia máxima.
  3. Escribe candidatos.fasta (REF primero) y llama a MAFFT.
  4. Verifica en el alineamiento cuántas secuencias conservan el motivo.

Requiere: biopython (pip install biopython) y mafft en el PATH.

Ejemplo:
  python preparar_alineamiento.py --pdb 1BK0.pdb --chain A \
      --motif 214,216,270 --motif-aa HDH \
      --homologs uniprot_ec_1.21.3.1.fasta --out homologos_alineados.fasta
"""
import argparse
import shutil
import subprocess
import sys

STD = set("ACDEFGHIKLMNPQRSTVWY")


def read_fasta(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                # id corto: sp|P05326|IPNS_EMENI -> P05326
                head = line[1:].split()[0]
                name = head.split("|")[1] if head.count("|") >= 2 else head
                while name in seqs:
                    name += "_dup"
                seqs[name] = []
            else:
                seqs[name].append(line)
    return {k: "".join(v).upper() for k, v in seqs.items()}


def write_fasta(path, seqs):
    with open(path, "w") as fh:
        for k, s in seqs.items():
            fh.write(f">{k}\n{s}\n")


def ref_from_pdb(pdb, chain_id):
    from Bio.PDB import PDBParser
    from Bio.Data.IUPACData import protein_letters_3to1 as t31
    s = PDBParser(QUIET=True).get_structure("x", pdb)
    chain = s[0][chain_id]
    seq, nums = [], []
    for r in chain:
        if r.id[0] != " ":          # saltar aguas y ligandos
            continue
        aa = t31.get(r.get_resname().capitalize())
        if aa is None:
            continue
        seq.append(aa)
        nums.append(r.id[1])
    return "".join(seq), nums


def make_identity_fn():
    from Bio import Align
    al = Align.PairwiseAligner()
    al.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    al.open_gap_score, al.extend_gap_score, al.mode = -10, -0.5, "global"

    def identity(a, b, denom):
        aln = al.align(a, b)[0]
        m = 0
        for (a0, a1), (b0, b1) in zip(*aln.aligned):
            m += sum(x == y for x, y in zip(a[a0:a1], b[b0:b1]))
        return m / denom
    return identity


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--chain", default="A")
    ap.add_argument("--motif", required=True, help="números PDB, p. ej. 214,216,270")
    ap.add_argument("--motif-aa", required=True, help="aminoácidos esperados, p. ej. HDH")
    ap.add_argument("--homologs", required=True, help="FASTA descargado de UniProt")
    ap.add_argument("--out", default="homologos_alineados.fasta")
    ap.add_argument("--min-id", type=float, default=0.40,
                    help="identidad mínima vs REF (por defecto 0.40)")
    ap.add_argument("--max-id", type=float, default=0.90,
                    help="identidad máxima entre secuencias conservadas")
    ap.add_argument("--len-tol", type=float, default=0.15,
                    help="tolerancia de longitud respecto a REF")
    ap.add_argument("--no-dedup", action="store_true",
                    help="omitir reducción de redundancia (p. ej. si bajaste UniRef90)")
    a = ap.parse_args()

    # 1. REF y motivo ------------------------------------------------------
    ref, nums = ref_from_pdb(a.pdb, a.chain)
    print(f"[1] REF: {len(ref)} residuos con coordenadas "
          f"(PDB {nums[0]}..{nums[-1]})")
    motif = [int(x) for x in a.motif.split(",")]
    motif_pos = []                       # índice 0-based en REF
    for n, exp in zip(motif, a.motif_aa):
        if n not in nums:
            sys.exit(f"[!] el residuo {n} no tiene coordenadas en la cadena")
        i = nums.index(n)
        motif_pos.append(i)
        ok = "OK" if ref[i] == exp else "¡NO COINCIDE!"
        print(f"    residuo {n}: {ref[i]} (esperado {exp}) {ok}")
        if ref[i] != exp:
            sys.exit("[!] corrige --motif / --motif-aa antes de continuar")

    missing = sorted(set(range(nums[0], nums[-1] + 1)) - set(nums))
    print(f"    números sin coordenadas dentro del rango: {missing or 'ninguno'}")
    offs = {n - (i + 1) for n, i in zip(motif, motif_pos)}
    if len(offs) == 1:
        print(f"    --pdb-offset para el --dry-run: {offs.pop()}")
    else:
        print("    [!] hay huecos entre los residuos del motivo: en --dry-run "
              "usa un residuo a la vez o corre sin --dry-run")

    # 2. Filtrado ----------------------------------------------------------
    raw = read_fasta(a.homologs)
    print(f"[2] {len(raw)} secuencias leídas")
    lo, hi = (1 - a.len_tol) * len(ref), (1 + a.len_tol) * len(ref)
    keep = {}
    for k, s in raw.items():
        bad = sum(c not in STD for c in s)
        if bad / len(s) > 0.01:
            continue                     # demasiados X, B, Z, U...
        if not (lo <= len(s) <= hi):
            continue
        keep[k] = s
    print(f"    tras filtro de letras y longitud ({lo:.0f}-{hi:.0f}): {len(keep)}")

    identity = make_identity_fn()
    same_func = {}
    for k, s in keep.items():
        if identity(ref, s, len(ref)) >= a.min_id:
            same_func[k] = s
    print(f"    con identidad >= {a.min_id:.2f} vs REF: {len(same_func)}")

    if not a.no_dedup:
        reps = {}
        for k, s in same_func.items():
            if all(identity(s, r, min(len(s), len(r))) < a.max_id
                   for r in reps.values()):
                reps[k] = s
        print(f"    tras quitar redundancia (>= {a.max_id:.2f}): {len(reps)}")
        same_func = reps
    if len(same_func) < 20:
        print("[!] pocas secuencias: la conservación será poco informativa")

    final = {"REF": ref}
    for k, s in same_func.items():
        if s != ref:
            final[k] = s
    write_fasta("candidatos.fasta", final)
    print(f"[3] candidatos.fasta escrito con {len(final)} secuencias")

    # 3. MAFFT -------------------------------------------------------------
    if shutil.which("mafft") is None:
        sys.exit("[!] mafft no está en el PATH. Instálalo (ver instrucciones) "
                 "y corre:  mafft --auto candidatos.fasta > aln.fasta")
    with open("aln_raw.fasta", "w") as fh:
        subprocess.run(["mafft", "--auto", "--thread", "-1", "candidatos.fasta"],
                       stdout=fh, check=True)
    aln = read_fasta("aln_raw.fasta")           # ya en mayúsculas
    write_fasta(a.out, aln)

    # 4. Verificación del motivo en el alineamiento ------------------------
    ref_aln = aln["REF"]
    cols, k = [], -1
    for c, ch in enumerate(ref_aln):
        if ch != "-":
            k += 1
            if k in motif_pos:
                cols.append(c)
    n_ok = 0
    for name, s in aln.items():
        if all(s[c] == exp for c, exp in zip(cols, a.motif_aa)):
            n_ok += 1
    print(f"[4] {n_ok}/{len(aln)} secuencias conservan el motivo "
          f"{a.motif_aa} en las columnas de REF")
    print(f"    alineamiento final: {a.out}  (usa --ref-id REF)")


if __name__ == "__main__":
    main()
