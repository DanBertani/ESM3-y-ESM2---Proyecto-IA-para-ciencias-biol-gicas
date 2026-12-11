import json, yaml, numpy as np
from pathlib import Path
from utils import read_fasta

ROOT = Path(__file__).resolve().parent.parent
def load_cfg(path=None):
    return yaml.safe_load(Path(path or ROOT / "config.yaml").read_text())

def load_reference(cfg):
    """Devuelve dict con secuencia de referencia y coordenadas de esqueleto (reference.json de 01_prepare_reference)."""
    seq = next(iter(read_fasta(ROOT / cfg["reference"]["fasta"]).values()))
    bb = json.loads((ROOT / "data" / "reference_backbone.json").read_text())   # {"idx(1-based)": [[N],[CA],[C]]}
    return seq, {int(k): np.array(v) for k, v in bb.items()}

def anchor_positions(cfg):
    a = cfg["anchors"]
    return sorted(set(a["chromophore"]) | set(a["catalytic"]))

def prompt_positions(cfg):
    """Posiciones (1-based) con coordenadas en el prompt: anclas + fragmento estructural."""
    pos = set(anchor_positions(cfg))
    fs = cfg.get("fragment_span") or []
    if len(fs) == 2: pos |= set(range(fs[0], fs[1] + 1))
    return sorted(pos)

def build_prompt(cfg, seq_ref, bb, length=None):
    """Prompt tipo artículo: identidad de aminoácido en las anclas + coordenadas de esqueleto en anclas∪fragmento.
    Se preserva el índice de la referencia (anclas en la misma posición)."""
    L = length or len(seq_ref)
    anchors = anchor_positions(cfg)
    s = ["_"] * L
    for p in anchors: s[p - 1] = seq_ref[p - 1]
    coords = np.full((L, 37, 3), np.nan, dtype=np.float32)       # atom37: 0=N, 1=CA, 2=C
    for p in prompt_positions(cfg):
        if p in bb: coords[p - 1, :3] = bb[p]
    return "".join(s), coords

def motif_crmsd(coords_pred, coords_prompt):
    """RMSD (Kabsch) sobre los átomos de esqueleto N,CA,C con coordenadas en el prompt."""
    from utils import kabsch_rmsd
    pred = np.asarray(coords_pred)[:, :3]; ref = coords_prompt[:, :3]
    m = ~np.isnan(ref).any(axis=(1, 2)) & ~np.isnan(pred).any(axis=(1, 2))
    if m.sum() < 3: return float("nan")
    return kabsch_rmsd(pred[m].reshape(-1, 3), ref[m].reshape(-1, 3))
