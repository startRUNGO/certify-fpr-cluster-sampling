# Synthetic data for the P5a Sudan smoke tests (no Sudan file is read).  Test helper, not a test module.
import sudan_caps  # noqa: F401
import numpy as np


def make_synth(seed=7, n_pat=(14, 14), imgs=(2, 6), obj=(15, 60), prefix=("GS", "SOR")):
    """Returns dict(field_id, subsite, patient, field_patient, s={seed: scores}) for two subsites; every object is a negative."""
    rng = np.random.default_rng(seed)
    field, subsite, patient = [], [], []
    for sub, npat in zip(prefix, n_pat):
        for p in range(npat):
            pid = f"{sub[0]}{p:03d}"
            for i in range(int(rng.integers(imgs[0], imgs[1]))):
                f = f"{sub}|{pid}|img{i:02d}"
                n = int(rng.integers(obj[0], obj[1]))
                field += [f] * n
                subsite += [sub] * n
                patient += [pid] * n
    field, subsite, patient = np.array(field), np.array(subsite), np.array(patient)
    off = {f: rng.normal(0, 0.3) for f in np.unique(field)}
    base = np.array([off[f] for f in field]) + rng.normal(0, 1.0, len(field))
    scores = {sd: base + rng.normal(0, 0.05, len(field)) for sd in (41, 42, 43, 44, 45)}
    fp = {f: p for f, p in zip(field, patient)}
    return dict(field=field, subsite=subsite, patient=patient, field_patient=fp, s=scores)


def logits_from_scores(scores):
    """(N, 2) logits with logit1 - logit0 = s."""
    return {sd: np.stack([-s / 2, s / 2], 1) for sd, s in scores.items()}


class PosInputs:
    """Inputs with positives (about 6 % of the objects, scores shifted by +2) for the one-site frozen-code identity test."""
    def __init__(self, synth, pos_seed=3):
        self.syn = synth
        rng = np.random.default_rng(pos_seed)
        self.y = (rng.random(len(synth["field"])) < 0.06).astype(np.int64)

    def load_site(self, sd, site):
        s = self.syn["s"][sd] + 2.0 * self.y
        return s.astype(float), self.y.copy(), self.syn["field"]
