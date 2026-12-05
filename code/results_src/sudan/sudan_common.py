# P5a Sudan confirmation (prereg DRAFT v2 / SPEC v2): shared helpers and pins.  WRITTEN, NOT RUN.
# Nothing here reads Sudan data.  Pins are copied from the sealed M5 preregistration (lines 16-22, 82-93) and the Sudan prereg v2 section 0.2 / 0.3.
import sudan_caps  # noqa: F401  (thread caps, must be first)
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
import os  # noqa: E402
# frozen root: SUDAN_FROZEN_ROOT first (VM: <VM_HOME>/P5_StainRef/sudan_frozen_root_<UTC>), else .../Paper5_StainRef next to this folder (Mac)
P5_ROOT = Path(os.environ["SUDAN_FROZEN_ROOT"]) if os.environ.get("SUDAN_FROZEN_ROOT") else HERE.parents[1]


def ckpt_dir(root=None):
    """Checkpoint directory: SUDAN_CKPT_DIR first, else <root>/results_src/m5/vendor.  Files a2_s41.pth .. a2_s45.pth (shas in CKPT_SHAS)."""
    if os.environ.get("SUDAN_CKPT_DIR"):
        return Path(os.environ["SUDAN_CKPT_DIR"])
    return Path(root or P5_ROOT) / "results_src" / "m5" / "vendor"


# ---- pins -------------------------------------------------------------------------------------------------------------------------------------------
SUD_DEFAULT = "<DATA>/p5a_sudan_20261204T114455Z"
PIN_PNG_SUMS = "65cda8284528d231abba09c5d96d11769e93eb73481325c647e82a63b530510e"      # SHA256SUMS_406_png_preseal.txt
PIN_GT = {"GS": "01eef5e37eacc575a5ef962ead2193d01c48f2598bc848206ca8b4bdc8296848",     # stageA/GS/thin/GT/Negative Samples.csv
          "SOR": "0662889fd74bd19c1ca3923965a9af0a71a51f8a1e158ea03b36c4d0c6f0672f"}   # stageA/SOR/thin/GT/Negative Samples.csv
PATIENT_SOURCE = "gt"           # manager's read-only check 2026-12-04 (SPEC v2 section 1 item 3)
PATIENT_COL = "patient_id"      # matched case-insensitively ('Patient_id' in GS, 'patient_id' in SOR)
PATIENT_RE = None               # never used when PATIENT_SOURCE == 'gt' (folder names do not always equal <patient>_<slide>)
N_PNG, N_THUMBS, N_CELLS_GT = 406, 22, 107239
EXPECT_SITES = {"GS": (45, 197), "SOR": (45, 209)}   # (patients, images)

# frozen files: name -> (path relative to the frozen root, sha256).  Root layout = Paper5_StainRef (results_src/..., stage1/...).
FROZEN = {
    "m3_split_dev_eval": ("results_src/m3/split/m3_split_dev_eval.py", "cbf1e7f4f33dd1c74cbfd0f3ac4d34a397e8a7ef44b82c9365ca117733bf6457"),
    "m3_replay_lib": ("results_src/m3/k2prep/m3_replay_lib.py", "ed9d1f17701c9f30e92df0152a1c10bec6f7ee2d2bc392e65d617962ff0081de"),
    "m3_k12_dev_eval": ("results_src/m3/k2prep/m3_k12_dev_eval.py", "0091a3337074a227e404f0585966b87a9f5e9e55cfbb8dd766df7e4618893b67"),
    "m3_stress": ("results_src/m3/stress/m3_stress.py", "75eb9afd3a130b00170757c4027f8b158bf95deb0ad6124229e9292c60e2d1ad"),
    "m3_k1vb_dev_eval": ("results_src/m3/k1vb/m3_k1vb_dev_eval.py", "7b7e6ecda22b789c573451c757b6e197d747f77e10bcfc201ccdb85921e25abd"),
    "m3_k1v_precheck": ("results_src/m3/k1vb/m3_k1v_precheck.py", "0e6aa9f8f423dbaed286db969afa8a14c9ce477e37bba962732d3b411002147c"),
    "mh_infer": ("results_src/mh/mh_infer.py", "594e3549e3cdc6fb93b0d50e54439c36a91b48919598c328c287fa79bbdba48d"),
    "prod": ("stage1/p5stage/prod.py", "e638f61e146e69c8f6993f3eb9c2ea42d2a7f5edcd7bce4e2c2ba889e078de68"),
    "e7_crop_v2": ("results_src/m5/vendor/e7_crop_v2.py", "5432a2fe4e78668388dff5143863ac2f8c2f38905700d6561e0242aabaec126a"),
    "malarianet": ("results_src/m5/vendor/malarianet.py", "c51cc13deffd1a31cffd6af3dda1636dd5353f2f806baf3545d3fd709aff56f1"),
}
CKPT_SHAS = {41: "049aade5ce6481fc5f7c7bf63e09d33ceb4e2cb190f5f050451509f98578f1f1", 42: "9d56a35ce40941d0c52467b0a3797301e39026e663b330af3c088c487e3e4014",
             43: "b0125a2a70282adacc4fa76e2804d90ccba7ad66591a9298091d4ec7b62b538b", 44: "2da90395266ddc10c3e525387149a0fce4d5f7c3d83c754bc6fa2ac891c936ab",
             45: "f4cb22539b8ee452a8279abdd1fc3e03e2bb72466af7105210fb067c700cb7b2"}
SP_JSON_SHA = "364ebc0819f1ac80d5db7a9ef373d08815591f592f9fed93b5676b7564288ec7"
PLATT_PINS = {41: (1.3435275318401698, 0.7925587857445654), 42: (1.3285637311491154, 0.6609026438276017), 43: (1.2593773240565085, 0.7324933734980241),
              44: (1.290789659587087, 0.7766941603495804), 45: (1.2591539840215842, 0.5389064779958056)}
SEEDS = (41, 42, 43, 44, 45)

STEPS = ("index", "construct-calib", "construct-montage", "construct-full", "infer", "eval")
START_WORDS = frozenset({"开始", "start", "START", "begin"})
DONE_WORDS = frozenset({"完成", "done", "DONE", "finish"})


# ---- hashing and writing (every output opened with 'x') ------------------------------------------------------------------------------------------------
def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def write_x(path, data):
    """Create a NEW file ('x'); bytes -> binary, str -> utf-8 with LF line ends."""
    if isinstance(data, bytes):
        with open(path, "xb") as fh:
            fh.write(data)
    else:
        with open(path, "x", encoding="utf-8", newline="\n") as fh:
            fh.write(data)


def write_json_x(path, obj):
    write_x(path, json.dumps(obj, indent=1, ensure_ascii=False, allow_nan=False) + "\n")


def write_sums(d):
    """SHA256SUMS of every file in directory d (flat), written with 'x' (it must not exist yet)."""
    d = Path(d)
    lines = "".join(f"{sha256_file(p)}  {p.name}\n" for p in sorted(d.iterdir()) if p.name != "SHA256SUMS" and p.is_file())
    write_x(d / "SHA256SUMS", lines)


def read_sums(d):
    """SHA256SUMS of a directory -> {name: sha}.  The file must list exactly the files present (apart from itself) and every sha must match."""
    d = Path(d)
    sums = {}
    for ln in (d / "SHA256SUMS").read_text().splitlines():
        if ln:
            h, n = ln.split("  ", 1)
            assert n not in sums, ("duplicate line in SHA256SUMS", n)
            sums[n] = h
    present = {p.name for p in d.iterdir() if p.name != "SHA256SUMS"}
    assert set(sums) == present, ("SHA256SUMS does not list exactly the files present", sorted(set(sums) ^ present))
    for n, h in sums.items():
        assert sha256_file(d / n) == h, ("sha mismatch", n)
    return sums


def check_out_name(out, prefix):
    """Result directories are fresh and UTC-stamped: <prefix>_YYYYmmddTHHMMSSZ, and must not exist."""
    out = Path(out)
    assert re.fullmatch(prefix + r"_\d{8}T\d{6}Z", out.name), ("output directory name must be <prefix>_<UTC>", out.name, prefix)
    assert not out.exists(), ("output exists", str(out))
    return out


# ---- ledger ---------------------------------------------------------------------------------------------------------------------------------------
class LedgerError(Exception):
    pass


def ledger_state(ledger_path, step):
    """Last event of `step` in LEDGER_sudan.tsv: 'start', 'done' or None.  Line format (assumed, see report): utc <TAB> step <TAB> event <TAB> free text...
    event is one of START_WORDS / DONE_WORDS.  Lines starting with '#' and blank lines are ignored."""
    p = Path(ledger_path)
    if not p.is_file():
        return None
    state = None
    for ln in p.read_text(encoding="utf-8").splitlines():
        if not ln.strip() or ln.startswith("#"):
            continue
        f = ln.split("\t")
        if len(f) < 3 or f[1].strip() != step:
            continue
        ev = f[2].strip()
        if ev in START_WORDS:
            state = "start"
        elif ev in DONE_WORDS:
            state = "done"
    return state


def require_ledger_open(ledger_path, step):
    """Called BEFORE any image or score is read: the step must have a start line and no later done line."""
    assert step in STEPS, ("unknown ledger step", step)
    st = ledger_state(ledger_path, step)
    if st != "start":
        raise LedgerError(f"ledger {ledger_path}: step {step!r} is not open (last state {st!r}); write the start line in its own checked command first")
    return True


# ---- verbatim-copy check -------------------------------------------------------------------------------------------------------------------------------
def check_verbatim(own_text, ref_lines, tag, required):
    """Every '# >>> verbatim <tag> a-b' ... '# <<<' block of own_text equals ref_lines[a-1:b] after stripping indentation.  `required` = exact set of (a, b)
    that must be present (so a block cannot be dropped silently).  Returns the list of (a, b) found."""
    own = own_text.splitlines()
    found = []
    i = 0
    while i < len(own):
        mo = re.match(r"\s*# >>> verbatim " + re.escape(tag) + r" (\d+)-(\d+)\s*$", own[i])
        if mo:
            a, b = int(mo.group(1)), int(mo.group(2))
            j = i + 1
            blk = []
            while not re.match(r"\s*# <<<\s*$", own[j]):
                blk.append(own[j].strip())
                j += 1
            ref = [x.strip() for x in ref_lines[a - 1:b]]
            assert blk == ref, ("verbatim block differs", tag, a, b)
            found.append((a, b))
            i = j
        i += 1
    assert sorted(found) == sorted(required), ("verbatim blocks present differ from the required set", tag, found, required)
    return found


# ---- frozen code ----------------------------------------------------------------------------------------------------------------------------------
def frozen_path(root, name):
    return Path(root) / FROZEN[name][0]


def assert_frozen_shas(root, names=None):
    """Assert the sha256 of the frozen files (default: all) under `root` against the pins.  Called before anything is imported or run."""
    out = {}
    for n in (names or FROZEN):
        p = frozen_path(root, n)
        assert p.is_file(), ("frozen file missing", str(p))
        h = sha256_file(p)
        assert h == FROZEN[n][1], ("frozen file sha mismatch", n, h)
        out[n] = h
    return out
