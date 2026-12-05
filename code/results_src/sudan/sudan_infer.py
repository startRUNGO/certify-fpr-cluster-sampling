# P5a Sudan confirmation: step "infer" (SPEC v2 section 3).  VM, GPU.  WRITTEN, NOT RUN.  THE ONLY INFERENCE (prereg section 8): seeds 41..45, each once.
# Front end and model construction are copied text from results_src/mh/mh_infer.py (sha 594e3549): lines 11, 13-24 and 28-33; at start-up each '# >>> verbatim mh_infer a-b'
#   block is asserted equal to those lines (after stripping indentation).  Pins asserted before any crop is read: mh_infer.py, prod.py e638f61e, malarianet.py c51cc13d, the five
#   checkpoints, the manifest sha (--manifest_sha) and every crop sha (manifest column crop_sha256, checked file by file immediately before load_one).
# Front end = legacy_float_pr_od (load_one((path, True))) -> PIL BILINEAR 128x128 -> ImageNet normalisation, batch 512, score s = logit[1] - logit[0] is formed later by the evaluator.
#   torch default settings (TF32 untouched), cudnn.benchmark False, deterministic algorithms NOT enabled (as the archived pipeline), torch.set_num_threads(SUDAN_THREADS).
# Writes ONLY into a NEW <VMH>/runs/sudan_infer_<UTC>/ : ids_sudan.npz, a2_s{41..45}_sudan_logits.npz, crop_sha256.txt, infer_record.json, SHA256SUMS (every file 'x').
#   Loads no Platt, no sp.json, no NIH fold, and calls no evaluation code.  Crops are decoded BEFORE the output directory is created, so a bad crop leaves no directory.
# Usage: python -I -B sudan_infer.py --crops_dir <SUD>/construct_<UTC> --manifest_sha <sha> --out <VMH>/runs/sudan_infer_<UTC> [--ledger <SUD>/LEDGER_sudan.tsv]
#        env: SUDAN_THREADS=4 (wrapper), SUDAN_FROZEN_ROOT (default: Paper5_StainRef layout), optional SUDAN_PROD_PY / SUDAN_MODEL_PY / SUDAN_MH_INFER_PY for a different layout.
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sudan_caps  # noqa: E402,F401
import argparse  # noqa: E402
import csv  # noqa: E402
import importlib.util  # noqa: E402
import platform  # noqa: E402
from multiprocessing import Pool  # noqa: E402
from pathlib import Path  # noqa: E402
import numpy as np  # noqa: E402
import torch  # noqa: E402
from PIL import Image  # noqa: E402
import sudan_common as C  # noqa: E402

ROOT = Path(os.environ.get("SUDAN_FROZEN_ROOT", str(C.P5_ROOT)))
MH_INFER = Path(os.environ.get("SUDAN_MH_INFER_PY", str(C.frozen_path(ROOT, "mh_infer"))))
PROD = Path(os.environ.get("SUDAN_PROD_PY", str(C.frozen_path(ROOT, "prod"))))
MODEL_PY = Path(os.environ.get("SUDAN_MODEL_PY", str(C.frozen_path(ROOT, "malarianet"))))
MH_BLOCKS = [(11, 11), (13, 24), (28, 33)]
SEEDS = C.SEEDS
SMOKE = os.environ.get("SUDAN_SMOKE") == "1"          # local synthetic tests only: allows a non-cuda device
assert C.sha256_file(MH_INFER) == C.FROZEN["mh_infer"][1], "mh_infer.py sha mismatch"
assert C.sha256_file(PROD) == C.FROZEN["prod"][1], "prod.py sha mismatch"
assert C.sha256_file(MODEL_PY) == C.FROZEN["malarianet"][1], "malarianet.py sha mismatch"
assert PROD.parent.name == "p5stage", "prod.py must sit in a package directory named p5stage"
sys.path.insert(0, str(PROD.parents[1]))
from p5stage.prod import legacy_float_pr_od  # noqa: E402
spec = importlib.util.spec_from_file_location("malarianet", MODEL_PY)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
IMG = 128
DEV = os.environ.get("SUDAN_INFER_DEVICE", "cuda") if SMOKE else "cuda"

# >>> verbatim mh_infer 11-11
GIEMSA = [[[[0.15]], [[-0.70]], [[0.70]]], [[[0.70]], [[0.15]], [[-0.70]]], [[[0.58]], [[0.58]], [[0.58]]]]
# <<<
# >>> verbatim mh_infer 13-24
IMNET_MEAN = torch.tensor([0.485, 0.456, 0.406]).view(1, 3, 1, 1); IMNET_STD = torch.tensor([0.229, 0.224, 0.225]).view(1, 3, 1, 1)
def build_model(seed):
    torch.manual_seed(seed); m = mod.MalariaNet()
    with torch.no_grad(): m.scfe.stain_proj.weight.copy_(torch.tensor(GIEMSA, dtype=m.scfe.stain_proj.weight.dtype))
    m.scfe.stain_proj.weight.requires_grad = False; return m
def strip(state):
    if not any(k.startswith("base.") for k in state): return state
    return {k[5:]: v for k, v in state.items() if k.startswith("base.")}
def load_one(args):
    p, pr = args; arr = np.asarray(Image.open(p).convert("RGB"), dtype=np.uint8)
    if pr: arr = legacy_float_pr_od(arr)
    return np.asarray(Image.fromarray(arr).resize((IMG, IMG), Image.BILINEAR), dtype=np.uint8)
# <<<
# >>> verbatim mh_infer 28-33
@torch.no_grad()
def infer(model, c, bs=512):
    lg = []; mean = IMNET_MEAN.to(DEV); std = IMNET_STD.to(DEV)
    for i in range(0, len(c), bs):
        x = c[i:i+bs].to(DEV, non_blocking=True).float().div_(255.0); x = (x-mean)/std; o = model(x); o = o[0] if isinstance(o, tuple) else o; lg.append(o.float().cpu())
    return torch.cat(lg).numpy()
# <<<


def check_own_verbatim():
    return C.check_verbatim(Path(__file__).read_text(), MH_INFER.read_text().splitlines(), "mh_infer", MH_BLOCKS)


def load_model(seed, ckpt_dir):
    """The checkpoint statements of mh_infer.py main (build_model, strip, strict load), with the checkpoint file sha asserted first."""
    p = Path(ckpt_dir) / f"a2_s{seed}.pth"
    assert C.sha256_file(p) == C.CKPT_SHAS[seed], ("checkpoint sha mismatch", seed)
    blob = torch.load(p, map_location="cpu", weights_only=False)
    model = build_model(seed)
    model.load_state_dict(strip(blob["model_state_dict"]), strict=True)
    return model.eval()


def read_manifest(crops_dir, manifest_sha):
    d = Path(crops_dir)
    assert C.sha256_file(d / "manifest.csv") == manifest_sha, "manifest.csv sha differs from --manifest_sha"
    with open(d / "manifest.csv", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert rows, "empty manifest"
    assert len({r["file"] for r in rows}) == len(rows), "duplicate crop file in the manifest"
    assert all(r["label"] == "0" for r in rows), "a manifest label is not 0 (all Sudan detections are negatives)"
    assert all(r["subsite"] in ("GS", "SOR") for r in rows)
    assert all((d / "crops" / r["file"]).is_file() for r in rows), "missing crop file"
    return rows


def _load_checked(a):
    p, h = a
    assert C.sha256_file(p) == h, ("crop sha differs from the manifest", str(p))     # sha first, then the verbatim front end
    return load_one((str(p), True))


def load_cache(crops_dir, rows, nproc):
    """All crops through load_one((path, True)), in manifest order, into one contiguous uint8 NCHW tensor (same values and layout as mh_infer.cache)."""
    n = len(rows)
    buf = np.empty((n, 3, IMG, IMG), np.uint8)
    jobs = [(Path(crops_dir) / "crops" / r["file"], r["crop_sha256"]) for r in rows]
    with Pool(nproc) as pool:
        for i, arr in enumerate(pool.imap(_load_checked, jobs, chunksize=64)):
            assert arr.shape == (IMG, IMG, 3) and arr.dtype == np.uint8
            buf[i] = arr.transpose(2, 0, 1)
    return torch.from_numpy(buf)


def env_record():
    r = dict(python=platform.python_version(), numpy=np.__version__, torch=torch.__version__, torch_cuda=torch.version.cuda, platform=platform.platform(),
             cudnn_benchmark=bool(torch.backends.cudnn.benchmark), tf32_matmul=bool(torch.backends.cuda.matmul.allow_tf32), tf32_cudnn=bool(torch.backends.cudnn.allow_tf32),
             deterministic_algorithms=bool(torch.are_deterministic_algorithms_enabled()), torch_threads=int(torch.get_num_threads()), sudan_threads=sudan_caps.THREADS,
             device=DEV, PIL=Image.__version__)
    r["gpu"] = torch.cuda.get_device_name(0) if DEV == "cuda" and torch.cuda.is_available() else None
    return r


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--crops_dir", required=True)
    ap.add_argument("--manifest_sha", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--sud", default=C.SUD_DEFAULT)
    ap.add_argument("--ledger", default=None)
    ap.add_argument("--ckpt_dir", default=str(C.ckpt_dir(ROOT)))
    a = ap.parse_args(argv)
    out = C.check_out_name(a.out, "sudan_infer")
    blocks = check_own_verbatim()
    for sd in SEEDS:
        assert C.sha256_file(Path(a.ckpt_dir) / f"a2_s{sd}.pth") == C.CKPT_SHAS[sd], ("checkpoint sha mismatch", sd)
    assert DEV == "cuda" or SMOKE, "the real run is on cuda"
    if DEV == "cuda":
        assert torch.cuda.is_available(), "cuda is not available"
    C.require_ledger_open(a.ledger or str(Path(a.sud) / "LEDGER_sudan.tsv"), "infer")      # before any crop is read
    torch.backends.cudnn.benchmark = False
    torch.set_num_threads(sudan_caps.THREADS)
    rows = read_manifest(a.crops_dir, a.manifest_sha)
    cache = load_cache(a.crops_dir, rows, sudan_caps.THREADS)
    assert len(cache) == len(rows)
    out.mkdir(parents=False)
    n = len(rows)
    np_kw = dict(crop_file=np.array([r["file"] for r in rows]), field=np.array([r["field_id"] for r in rows]), y=np.zeros(n, dtype=np.int64),
                 subsite=np.array([r["subsite"] for r in rows]), patient=np.array([r["patient_id"] for r in rows]))
    with open(out / "ids_sudan.npz", "xb") as fh:
        np.savez_compressed(fh, **np_kw)
    C.write_x(out / "crop_sha256.txt", "".join(f"{r['crop_sha256']}  {r['file']}\n" for r in rows))
    lsha = {}
    for sd in SEEDS:                                  # 41 -> 45, each checkpoint infers the whole set exactly once
        model = load_model(sd, a.ckpt_dir).to(DEV).eval()
        lg = infer(model, cache)
        assert lg.shape == (n, 2), ("logits shape", lg.shape)
        fn = out / f"a2_s{sd}_sudan_logits.npz"
        with open(fn, "xb") as fh:
            np.savez_compressed(fh, logits=lg)
        lsha[str(sd)] = C.sha256_file(fn)
        del model, lg
        if DEV == "cuda":
            torch.cuda.empty_cache()
    C.write_json_x(out / "infer_record.json", dict(stage="infer", n_crops=n, n_fields=len(set(r["field_id"] for r in rows)), seeds=list(SEEDS), logits_sha256=lsha, manifest_sha256=a.manifest_sha,
                                                   env=env_record(), verbatim_blocks=[list(b) for b in blocks], script_sha256=C.sha256_file(__file__), common_sha256=C.sha256_file(C.HERE / "sudan_common.py"),
                                                   pins=dict(mh_infer=C.FROZEN["mh_infer"][1], prod=C.FROZEN["prod"][1], malarianet=C.FROZEN["malarianet"][1], ckpt=C.CKPT_SHAS),
                                                   batch_size=512, front_end="legacy_float_pr_od", note="no Platt, no sp.json, no NIH fold, no evaluation code"))
    C.write_sums(out)
    print("written", out)       # STOP


if __name__ == "__main__":
    main()
