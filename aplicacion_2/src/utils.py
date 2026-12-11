"""Funciones puras (numpy) compartidas por todos los scripts. Probadas en tests/test_logic.py."""
import json
from pathlib import Path
import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"
HYDROPHOBIC = set("AVILMFWYC")

# ---------------------------------------------------------------- E/S
def read_fasta(path):
    names, seqs, cur = [], [], []
    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            if names: seqs.append("".join(cur)); cur = []
            names.append(line[1:].split()[0])
        elif line.strip():
            cur.append(line.strip().upper())
    if names: seqs.append("".join(cur))
    return dict(zip(names, seqs))

def write_fasta(d, path):
    Path(path).write_text("".join(f">{k}\n{v}\n" for k, v in d.items()))

def read_jsonl(path):
    return [json.loads(l) for l in Path(path).read_text().splitlines() if l.strip()]

def write_jsonl(rows, path):
    Path(path).write_text("".join(json.dumps(r) + "\n" for r in rows))

# ---------------------------------------------------------------- Alineamiento
def _nw(a, b, match=2, mismatch=-1, gap=-3):
    """Needleman-Wunsch global (respaldo sin Biopython). Devuelve (a_alineada, b_alineada)."""
    n, m = len(a), len(b)
    S = np.zeros((n + 1, m + 1)); T = np.zeros((n + 1, m + 1), dtype=np.int8)
    S[:, 0] = gap * np.arange(n + 1); S[0, :] = gap * np.arange(m + 1)
    T[1:, 0] = 1; T[0, 1:] = 2
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            d = S[i-1, j-1] + (match if a[i-1] == b[j-1] else mismatch)
            u = S[i-1, j] + gap; l = S[i, j-1] + gap
            best = max(d, u, l); S[i, j] = best
            T[i, j] = 0 if best == d else (1 if best == u else 2)
    i, j, A, B = n, m, [], []
    while i > 0 or j > 0:
        t = T[i, j]
        if i > 0 and j > 0 and t == 0: A.append(a[i-1]); B.append(b[j-1]); i -= 1; j -= 1
        elif i > 0 and (t == 1 or j == 0): A.append(a[i-1]); B.append("-"); i -= 1
        else: A.append("-"); B.append(b[j-1]); j -= 1
    return "".join(A[::-1]), "".join(B[::-1])

def align(a, b):
    """Alineamiento global. Usa Biopython (BLOSUM62) si está instalado; si no, NW propio."""
    try:
        from Bio import Align
        from Bio.Align import substitution_matrices
    except ImportError:
        return _nw(a, b)
    al = Align.PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score, al.extend_gap_score = -10, -0.5
    al.mode = "global"
    best = al.align(a, b)[0]
    A, B, ia, ib = [], [], 0, 0
    for (s1, e1), (s2, e2) in zip(*best.aligned):
        while ia < s1: A.append(a[ia]); B.append("-"); ia += 1
        while ib < s2: A.append("-"); B.append(b[ib]); ib += 1
        for k in range(e1 - s1): A.append(a[s1 + k]); B.append(b[s2 + k])
        ia, ib = e1, e2
    while ia < len(a): A.append(a[ia]); B.append("-"); ia += 1
    while ib < len(b): A.append("-"); B.append(b[ib]); ib += 1
    return "".join(A), "".join(B)

def identity(a, b):
    """Identidad = columnas idénticas / len(a). Reproduce la convención del artículo:
    (229-96)/229 = 58 % para esmGFP vs tagRFP."""
    A, B = align(a, b)
    return sum(x == y and x != "-" for x, y in zip(A, B)) / len(a)

def nearest(query, db):
    """(nombre, identidad) del vecino más cercano de `query` en el dict `db`."""
    return max(((k, identity(query, v)) for k, v in db.items()), key=lambda t: t[1])

def mutated_positions(query, ref):
    """Posiciones (0-based en `query`) donde query difiere de ref según el alineamiento."""
    A, B = align(query, ref)
    pos, i = [], 0
    for x, y in zip(A, B):
        if x != "-":
            if x != y: pos.append(i)
            i += 1
    return pos

# ---------------------------------------------------------------- Geometría
def kabsch_rmsd(P, Q):
    """RMSD mínimo tras superposición óptima (Kabsch). P,Q: [N,3]."""
    P = np.asarray(P, float); Q = np.asarray(Q, float)
    P = P - P.mean(0); Q = Q - Q.mean(0)
    U, S, Vt = np.linalg.svd(P.T @ Q)
    d = np.sign(np.linalg.det(U @ Vt))
    R = U @ np.diag([1, 1, d]) @ Vt
    return float(np.sqrt(((P @ R - Q) ** 2).sum() / len(P)))

def contact_map(ca, dist=10.0):
    ca = np.asarray(ca, float)
    return np.linalg.norm(ca[:, None] - ca[None], axis=-1) < dist

def apc(M):
    M = np.asarray(M, float)
    rs, cs, tot = M.sum(0, keepdims=True), M.sum(1, keepdims=True), M.sum()
    return M - rs * cs / tot

def precision_at(score, contacts, k, min_sep=24):
    """Precisión de los k mejores contactos de largo alcance (|i-j|>min_sep)."""
    iu = np.triu_indices(len(score), k=min_sep + 1)
    s, c = score[iu], contacts[iu]
    top = np.argsort(-s)[:k]
    return float(c[top].mean()) if len(top) else float("nan")

# ---------------------------------------------------------------- Jacobiano categórico (Zhang et al., Ec. 7)
def categorical_jacobian(logits_fn, tokens, aa_ids, batch=64):
    """
    logits_fn(tokens[N,L]) -> logits[N,L,V]; tokens: [L] enteros; aa_ids: ids de los 20 aa.
    J[i,a,j,b] = logit_b en j tras mutar i->a, menos el logit_b en j de la secuencia original.
    Luego centrado (media 0 sobre a y b) y simetrizado (Métodos de Zhang et al.).
    Costo: L*A pasadas (p. ej. 229*20 = 4580).
    """
    tokens = np.asarray(tokens); L = len(tokens); A = len(aa_ids)
    wt = logits_fn(tokens[None])[0][:, aa_ids]
    muts = np.repeat(tokens[None], L * A, axis=0)
    for i in range(L):
        for a in range(A):
            muts[i * A + a, i] = aa_ids[a]
    out = [logits_fn(muts[s:s + batch])[:, :, aa_ids] for s in range(0, len(muts), batch)]
    J = np.concatenate(out).reshape(L, A, L, A) - wt[None, None]
    J = J - J.mean(1, keepdims=True) - J.mean(3, keepdims=True) + J.mean((1, 3), keepdims=True)
    return 0.5 * (J + J.transpose(2, 3, 0, 1))

def jacobian_contacts(J):
    """Mapa L x L: norma de Frobenius sobre (a,b) + corrección APC (Ec. 5-6)."""
    M = np.sqrt((J ** 2).sum((1, 3)))
    np.fill_diagonal(M, 0)
    return apc(M)

# ---------------------------------------------------------------- Reloj evolutivo
def fit_clock(identity_vals, mya, n_boot=2000, seed=0):
    """identidad = a + b*MYA (b<0), con bootstrap. Elección propia: el texto principal del
    artículo no detalla la forma funcional de su estimador."""
    x = np.asarray(mya, float); y = np.asarray(identity_vals, float)
    rng = np.random.default_rng(seed)
    def fit(ix):
        b, a = np.polyfit(x[ix], y[ix], 1); return a, b
    a, b = fit(np.arange(len(x)))
    boots = []
    for _ in range(n_boot):
        ix = rng.integers(0, len(x), len(x))
        if len(set(x[ix])) >= 2:
            p = fit(ix)
            if p[1] < 0: boots.append(p)
    boots = np.array(boots)
    invert = lambda idn, p=(a, b): (idn - p[0]) / p[1]
    ci = lambda idn: np.percentile([invert(idn, p) for p in boots], [2.5, 97.5])
    r2 = 1 - ((y - (a + b * x)) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    return dict(a=a, b=b, r2=r2, invert=invert, ci=ci)
