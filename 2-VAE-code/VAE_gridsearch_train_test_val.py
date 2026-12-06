#!/usr/bin/env python
# coding: utf-8
"""
VAE grid search with a protein-grouped train / validation / test split.

Why this exists
----------------
An earlier version of this grid search trained and validated on the same rows
(Train = Test = Input), so early stopping monitored the training loss, every
reported metric was in-sample, and in the 2026-09-10 runs early stopping
effectively never fired (727-999 epochs against a cap of 999). This script is
the same driver/worker grid search with a real hold-out.

Each combination is trained in its own subprocess. TensorFlow and CUDA do not
return memory to the operating system within a long-running process, so
training the whole grid in one process accumulates memory until the machine
fails; a subprocess returns all of its memory when it exits. The same file is
both the driver and the worker, and the driver never imports TensorFlow.

The split
---------
Rows are PTM events. They are split 80 / 10 / 10 (by default) into train,
validation and test sets:

* Grouped by protein. Sites on one protein, and especially on one peptide, have
  nearly identical profiles, so a site-level split would leak.
* Stratified by modification type x detection-frequency tertile (number of
  observed runs per row), with sklearn's StratifiedGroupKFold, so that each set
  has the same mix of modifications and of sparse and dense rows. Very rare
  modifications (e.g. three succinylation events) may land in one set only.
* No single protein may make up more than --max-holdout-share (default 10%)
  of a hold-out set. Proteins above that size are forced into train. The
  threshold in rows is max_holdout_share x min(val_frac, test_frac) x n_rows,
  so it follows the size of the dataset and of the hold-out sets, and no
  protein is named anywhere in the code. A protein that large would otherwise
  dominate the validation metrics, and its sites are strongly correlated, so it
  adds little independent information. The proteins forced into train, and the
  threshold, are recorded in split-params.json. (On the 2026-09-10 matrix,
  7,644 rows, the threshold is 76 rows and only one protein exceeds it.)
* One split for the whole grid. It is drawn once by the driver from
  --split-seed, which is independent of the per-combo seed, and written to
  <output folder>/split.csv with its parameters in split-params.json. Every
  combo and replicate trains on the same rows, so grid cells are comparable. A
  rerun into the same folder reuses the existing split. --split-file reuses a
  split from elsewhere, e.g. to retrain into a new folder on the same rows.

Each model folder gets a copy of split.csv, and its provenance.json records the
split's SHA-256.

How the three sets are used
---------------------------
* train: gradient updates.
* val:   early stopping (--monitor), and model selection across the grid in
         VAE_validation.py.
* test:  never seen during training or selection. Its metrics are computed once
         at the end and stored, for reporting the generalisation of the final
         choice. Do not select on them.

The model trained on the train rows is the final model: it is not refit on all
rows. The encoder is amortised, so val and test PTMs still get latent vectors
and enter the network like any other PTM, and the network itself can be checked
for memorisation by comparing edges that touch held-out PTMs with edges among
training PTMs.

Early stopping
--------------
--monitor val_loss (default) is the validation negative ELBO,
rec_weight * rec_raw + KL, on the validation rows with dropout off. It is
stochastic, because test_step samples z, hence the default patience of 25
rather than 10. --monitor val_cos_observed instead uses the deterministic mean
per-sample cosine over observed entries of the validation rows (mu decoded, no
sampling, missing entries masked), which a callback computes after every
epoch. Both are written to history.csv in each model folder, whichever is
monitored.

Do not monitor val_cos_observed with a short patience. It is not monotone
early in training: observed values are all positive, so a nearly flat
reconstruction already scores high on the masked cosine (0.92 after one epoch
in a smoke test), and the value drops before it climbs. With patience 1 the
smoke test stopped at epoch 1 and kept that untrained model. val_loss has no
such dip.

Missing values
--------------
Missing entries are filled with 0 and the loss runs over all features. The matrix has no observed zeros, so 0
always means "not detected", and the model is trained to reproduce the
detection pattern as well as the observed values.

Usage
-----
    python VAE_gridsearch_train_test_val.py <data.pkl.gz> -f <output folder> \\
        -p grid-search-params.json -b 512 --gpu 0

Progress is checkpointed to <output folder>/.checkpoint.json by parameter
tuple, so re-running the same command resumes. Per-combo seeds are derived from
the parameter tuple, so a combo always gets the same seed.

Dropout
-------
dropout_rate (encoder dropout after the first dense layer) is part of the grid.
A combination is (loss_type, hidden_dim1, hidden_dim2, latent_dim,
rec_weight_exp, dropout_rate, replicate_idx). Grid files with the old 6-value
combinations still load: they train with dropout_rate 0.25, the VAE_bilayer
default, and keep their old seeds and checkpoint entries. A 7-value combination
has a different seed from the 6-value one, even with dropout_rate 0.25, because
the seed is derived from the tuple as written.
"""
import os, sys, json, shutil, hashlib, argparse, subprocess, warnings
from collections import Counter
from datetime import date
from itertools import product


SPLIT_NAME = 'split.csv'
SPLIT_PARAMS_NAME = 'split-params.json'
SPLITS = ('train', 'val', 'test')


def parse_cli() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument('train', metavar='training data', type=str, help="Path to the MoDPA matrix (.pkl or .pkl.gz)")
    p.add_argument('-f', '--savefld', dest='savefld', type=str, default=date.today().isoformat(), help="Output folder (default: today's date)")
    p.add_argument('-p', '--params', '--txt-params', dest='params_file', type=str, default=None,
                   help="Path to a JSON file containing parameter combinations. If omitted, the built-in grid is used and written to grid-search-params.json.")
    p.add_argument('-e', '--patience', dest='patience', type=int, default=25,
                   help="Early stopping patience in epochs (default: 25; the validation loss is stochastic)")
    p.add_argument('-d', '--min-delta', dest='min_delta', type=float, default=0.0,
                   help="Early stopping min_delta (default: 0.0). Recorded in provenance.json.")
    p.add_argument('--monitor', dest='monitor', choices=('val_loss', 'val_cos_observed'), default='val_loss',
                   help="Early stopping quantity: val_loss (validation negative ELBO, minimised) or "
                        "val_cos_observed (deterministic cosine over observed entries of the validation "
                        "rows, maximised). Default: val_loss. val_cos_observed dips early in "
                        "training, so use it only with a long patience (see the module docstring).")
    p.add_argument('--max-epochs', dest='max_epochs', type=int, default=999, help="Epoch cap (default: 999)")
    p.add_argument('-b', '--batch-size', dest='batch_size', type=int, default=256, help="Batch size for training (default: 256)")
    p.add_argument('-l', '--learning-rate', dest='learning_rate', type=float, default=1e-3,
                   help="Adam learning rate (default: 1e-3). Recorded in provenance.json.")
    p.add_argument('--gpu', dest='gpu', type=str, default='0', help="Which GPU to use (default: 0)")
    p.add_argument('--nondeterministic-ops', dest='nondeterministic_ops', action='store_true',
                   help="Skip tf.config.experimental.enable_op_determinism(). Faster, but runs are "
                        "no longer bitwise reproducible. The choice is recorded in provenance.json.")
    p.add_argument('--free-bits', dest='free_bits', type=float, default=0.001,
                   help="Nats per latent dimension below which a dimension is not penalised "
                        "(default: 0.001, safety valve).")
    # --- split ---
    p.add_argument('--split-file', dest='split_file', type=str, default=None,
                   help="Use this split.csv instead of drawing one. It is copied into the output folder.")
    p.add_argument('--split-seed', dest='split_seed', type=int, default=20261110,
                   help="Seed for drawing the split (default: 20261110). Independent of the combo seeds.")
    p.add_argument('--val-frac', dest='val_frac', type=float, default=0.10,
                   help="Approximate fraction of rows in the validation set (default: 0.10)")
    p.add_argument('--test-frac', dest='test_frac', type=float, default=0.10,
                   help="Approximate fraction of rows in the test set (default: 0.10)")
    p.add_argument('--max-holdout-share', dest='max_holdout_share', type=float, default=0.10,
                   help="Largest share of a hold-out set that one protein may make up (default: 0.10). "
                        "Proteins with more rows than max_holdout_share x min(val_frac, test_frac) "
                        "x n_rows are forced into train. Use 1 to force nothing.")
    p.add_argument('--restart-from', dest='restart_from', type=int, default=None,
                   help="Restart the grid search from this displayed iteration number (1-based) and rerun every iteration from there onward. If omitted, resume normally from the checkpoint.")
    p.add_argument('--worker-idx', dest='worker_idx', type=int, default=None,
                   help=argparse.SUPPRESS)
    return p.parse_args()


def get_checkpoint_path(savefld):
    return os.path.join(savefld, '.checkpoint.json')


CHECKPOINT_VERSION = 2
# A combination is (loss_type, hidden_dim1, hidden_dim2, latent_dim,
# rec_weight_exp, dropout_rate, replicate_idx). The legacy 6-value form, used by
# grids written before dropout was searched, has no dropout_rate and means dropout_rate = DEFAULT_DROPOUT. Legacy tuples are
# kept as they are, not padded, so their seeds and checkpoint entries do not change.
PARAMETER_COUNT = 7
LEGACY_PARAMETER_COUNT = 6
DEFAULT_DROPOUT = 0.25  # VAE_bilayer default


# ---------------------------------------------------------------------------
# Reproducibility
# ---------------------------------------------------------------------------

def combo_seed(combo) -> int:
    """Derive a reproducible seed from the parameter tuple itself.

    A combo therefore gets the same seed in every run. The split is drawn from a separate seed
    (--split-seed), so changing the grid never changes the split.
    """
    payload = json.dumps(list(combo), sort_keys=True).encode()
    return int.from_bytes(hashlib.sha256(payload).digest()[:4], "big") % (2 ** 31 - 1)


def set_seed(seed: int, deterministic_ops: bool = True) -> None:
    """Make a training run bitwise reproducible on the same hardware.

    Must be called before the model is constructed. Imports are local so that
    the driver process never loads TensorFlow.
    """
    import random
    import numpy as np
    import tensorflow as tf

    random.seed(seed)
    np.random.seed(seed)
    tf.keras.utils.set_random_seed(seed)  # python, numpy and TF in one call
    if deterministic_ops:
        try:
            tf.config.experimental.enable_op_determinism()
        except Exception as exc:  # pragma: no cover - depends on TF build
            print(f"WARNING: enable_op_determinism() failed ({exc}). "
                  "Runs will not be bitwise reproducible.")


# ---------------------------------------------------------------------------
# Provenance
# ---------------------------------------------------------------------------

def file_sha256(path: str, chunk_size: int = 1 << 20) -> str:
    """SHA-256 of a file, read in chunks so large inputs are not slurped."""
    digest = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(chunk_size), b''):
            digest.update(chunk)
    return digest.hexdigest()


def git_provenance() -> dict:
    """Record the commit and whether the working tree was clean."""
    repo_dir = os.path.dirname(os.path.abspath(__file__))

    def _run(cmd):
        try:
            out = subprocess.run(cmd, cwd=repo_dir, capture_output=True,
                                 text=True, timeout=10)
        except (OSError, subprocess.SubprocessError):
            return None
        return out.stdout.strip() if out.returncode == 0 else None

    commit = _run(['git', 'rev-parse', 'HEAD'])
    status = _run(['git', 'status', '--porcelain'])
    return {
        'git_commit': commit,
        'git_dirty': None if status is None else bool(status),
        'git_uncommitted': status.splitlines() if status else [],
    }


def weights_fingerprint(model) -> str:
    """SHA-256 over the model's weight values, recorded in provenance.json."""
    import numpy as np
    digest = hashlib.sha256()
    for weight in model.get_weights():
        arr = np.ascontiguousarray(weight)
        digest.update(str(arr.dtype).encode())
        digest.update(str(arr.shape).encode())
        digest.update(arr.tobytes())
    return digest.hexdigest()


def unique_model_dir(parent: str, stem: str) -> str:
    """Create a model folder, refusing to merge into an existing one."""
    os.makedirs(parent, exist_ok=True)
    candidate, suffix = os.path.join(parent, stem), 1
    while True:
        try:
            os.makedirs(candidate, exist_ok=False)
            if suffix > 1:
                print(f"NOTE: {stem} already existed; this run was written to "
                      f"{os.path.basename(candidate)} rather than merged into it.")
            return candidate
        except FileExistsError:
            suffix += 1
            candidate = os.path.join(parent, f"{stem}-{suffix}")


# ---------------------------------------------------------------------------
# Train / validation / test split
# ---------------------------------------------------------------------------

def clean_node_name(raw: str) -> str:
    """Node name as written by VAE_encode.py and calculate_cosine_null.py.

    'P04406|139|K|[1]Acetyl' becomes 'P04406|139|K|1', so the split can be joined
    onto edge and cluster tables.
    """
    import re
    return ''.join(re.split(r'[][]', raw)[:2])


def draw_split(data_path, seed, val_frac, test_frac, max_holdout_share):
    """Draw the protein-grouped, stratified split. Returns (split table, notes).

    Two stages with StratifiedGroupKFold: first the test set is one fold of
    round(1 / test_frac) folds over all non-forced proteins; then the validation
    set is one fold of round((1 - test_frac) / val_frac) folds over the rest.
    Folds are balanced on the stratum labels, so fold sizes are approximate.
    """
    import numpy as np
    import pandas as pd
    from sklearn.model_selection import StratifiedGroupKFold

    data = pd.read_pickle(data_path)
    raw = data.index.astype(str)
    protein = raw.str.split('|').str[0]
    modification = raw.str.split('|').str[-1]
    n_runs = data.notna().sum(axis=1).to_numpy()
    # Tertiles on rank, so ties in n_runs do not leave a tertile empty.
    tertile = pd.qcut(pd.Series(n_runs).rank(method='first'), 3, labels=['low', 'mid', 'high'])
    stratum = np.array([f"{m}|{t}" for m, t in zip(modification, tertile)])

    table = pd.DataFrame({
        'node': raw,
        'name': [clean_node_name(r) for r in raw],
        'protein': protein,
        'modification': modification,
        'n_runs': n_runs,
        'detection_tertile': np.asarray(tertile, dtype=str),
        'stratum': stratum,
        'split': 'train',
    })

    sizes = table.protein.value_counts()
    # Largest protein allowed in a hold-out set, in rows. Relative to the smaller
    # hold-out set, so the rule means the same thing for any dataset size.
    max_rows = max_holdout_share * min(val_frac, test_frac) * len(table)
    forced = set(sizes[sizes > max_rows].index)
    table['forced_train'] = table.protein.isin(forced)

    def one_fold(idx, n_splits, seed_offset):
        sgkf = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed + seed_offset)
        sub = table.loc[idx]
        with warnings.catch_warnings():
            # Rare strata (e.g. succinylation) have fewer members than folds.
            warnings.simplefilter('ignore', UserWarning)
            _, held = next(sgkf.split(sub, sub.stratum, groups=sub.protein))
        return sub.index[held]

    pool = table.index[~table.forced_train]
    test_idx = one_fold(pool, max(2, round(1 / test_frac)), 0)
    table.loc[test_idx, 'split'] = 'test'
    pool = table.index[(~table.forced_train) & (table.split == 'train')]
    val_idx = one_fold(pool, max(2, round((1 - test_frac) / val_frac)), 1)
    table.loc[val_idx, 'split'] = 'val'

    # Integrity: no protein in more than one set.
    per_protein = table.groupby('protein').split.nunique()
    assert (per_protein == 1).all(), "a protein was assigned to more than one set"

    notes = {
        'max_rows_per_protein_in_holdout': max_rows,
        'forced_train_proteins': {p: int(sizes[p]) for p in sorted(forced)},
        'rows': table.split.value_counts().reindex(SPLITS).astype(int).to_dict(),
        'proteins': table.groupby('split').protein.nunique().reindex(SPLITS).astype(int).to_dict(),
    }
    return table, notes


def prepare_split(args) -> str:
    """Return the path of the split used by this grid, creating it if needed.

    Order of precedence: an existing <savefld>/split.csv (a resumed run),
    --split-file, then a new split drawn from --split-seed. A --split-file that
    differs from an existing split.csv is refused, so one folder never mixes
    two splits.
    """
    import pandas as pd

    target = os.path.join(args.savefld, SPLIT_NAME)
    params_path = os.path.join(args.savefld, SPLIT_PARAMS_NAME)

    if os.path.exists(target):
        if args.split_file and file_sha256(args.split_file) != file_sha256(target):
            print(f"✗ {target} already exists and differs from --split-file {args.split_file}. "
                  "One output folder must use one split. Use a new folder.")
            sys.exit(1)
        print(f"Reusing the existing split: {target}")
    elif args.split_file:
        shutil.copyfile(args.split_file, target)
        with open(params_path, 'w') as f:
            json.dump({'source': os.path.abspath(args.split_file),
                       'sha256': file_sha256(target)}, f, indent=2)
        print(f"Using split from {args.split_file}, copied to {target}")
    else:
        table, notes = draw_split(args.train, args.split_seed, args.val_frac,
                                  args.test_frac, args.max_holdout_share)
        table.to_csv(target, index=False)
        params = {
            'split_seed': args.split_seed,
            'val_frac': args.val_frac,
            'test_frac': args.test_frac,
            'max_holdout_share': args.max_holdout_share,
            'grouping': 'protein accession (first field of the row name)',
            'stratification': 'modification type x detection-frequency tertile',
            'method': 'sklearn StratifiedGroupKFold, two stages (test, then val)',
            'data_file': os.path.abspath(args.train),
            'data_sha256': file_sha256(args.train),
            'sha256': file_sha256(target),
            **notes,
        }
        with open(params_path, 'w') as f:
            json.dump(params, f, indent=2)
        print(f"Drew a new split (seed {args.split_seed}): rows {notes['rows']}, "
              f"proteins {notes['proteins']}")
        if notes['forced_train_proteins']:
            print(f"Forced into train: {notes['forced_train_proteins']}")

    # Check that the split covers exactly the rows of the matrix.
    split = pd.read_csv(target)
    data_index = pd.read_pickle(args.train).index.astype(str)
    if set(split.node) != set(data_index) or len(split) != len(data_index):
        print(f"✗ {target} does not list exactly the rows of {args.train}.")
        sys.exit(1)
    return target


# ---------------------------------------------------------------------------
# Checkpointing
# ---------------------------------------------------------------------------

class LegacyCheckpointError(RuntimeError):
    """Raised when a checkpoint still identifies completed runs by index."""


def _normalise_combo(combo):
    """Return one JSON-loaded parameter combination as an immutable tuple."""
    if (not isinstance(combo, (list, tuple))
            or len(combo) not in (PARAMETER_COUNT, LEGACY_PARAMETER_COUNT)):
        raise ValueError(
            f"Each parameter combination must contain {PARAMETER_COUNT} values "
            "(loss_type, hidden_dim1, hidden_dim2, latent_dim, rec_weight_exp, dropout_rate, "
            f"replicate_idx), or {LEGACY_PARAMETER_COUNT} without dropout_rate; got {combo!r}."
        )
    if len(combo) == PARAMETER_COUNT:
        dropout = combo[5]
        if isinstance(dropout, bool) or not isinstance(dropout, (int, float)) or not 0 <= dropout < 1:
            raise ValueError(f"dropout_rate must be a number in [0, 1); got {dropout!r} in {combo!r}.")
    return tuple(combo)


def unpack_combo(combo):
    """Return (loss_type, h1, h2, latent_dim, rec_weight_exp, dropout_rate, replicate_idx).

    A legacy 6-value combination gets dropout_rate = DEFAULT_DROPOUT.
    """
    combo = _normalise_combo(combo)
    if len(combo) == LEGACY_PARAMETER_COUNT:
        L, h1, h2, ld, rwexp, replicate_idx = combo
        dropout = DEFAULT_DROPOUT
    else:
        L, h1, h2, ld, rwexp, dropout, replicate_idx = combo
    return L, h1, h2, ld, rwexp, float(dropout), replicate_idx


def load_checkpoint(savefld):
    """Load completed parameter tuples from the checkpoint."""
    checkpoint_path = get_checkpoint_path(savefld)
    if not os.path.exists(checkpoint_path):
        return {'version': CHECKPOINT_VERSION, 'completed': []}

    with open(checkpoint_path, 'r') as f:
        checkpoint = json.load(f)

    completed = checkpoint.get('completed', [])
    if any(isinstance(item, int) for item in completed):
        raise LegacyCheckpointError(
            "Legacy checkpoint detected: completed runs are stored as grid indices. "
            "Back up or remove .checkpoint.json and restart the search (use --restart-from 1 "
            "for a full rerun)."
        )

    return {
        'version': CHECKPOINT_VERSION,
        'completed': [_normalise_combo(combo) for combo in completed],
    }


def save_checkpoint(savefld, completed_list):
    """Persist completed parameter tuples as JSON arrays."""
    checkpoint_path = get_checkpoint_path(savefld)
    payload = {
        'version': CHECKPOINT_VERSION,
        'completed': [list(_normalise_combo(combo)) for combo in completed_list],
    }
    with open(checkpoint_path, 'w') as f:
        json.dump(payload, f, indent=2)


def _completion_mask(multi_list, completed_combos):
    """Match completed tuples to the current grid one occurrence at a time."""
    remaining_counts = Counter(completed_combos)
    mask = []
    for combo in multi_list:
        combo = tuple(combo)
        if remaining_counts[combo] > 0:
            mask.append(True)
            remaining_counts[combo] -= 1
        else:
            mask.append(False)
    return mask


def build_param_grid(args):
    """Build or load the hyperparameter grid.

    Each combination is (loss_type, hidden_dim1, hidden_dim2, latent_dim,
    rec_weight_exp, dropout_rate, replicate_idx). A JSON file may also hold
    legacy 6-value combinations without dropout_rate (the format of grids
    written before dropout was searched); those train with DEFAULT_DROPOUT.
    """
    if args.params_file is None:
        lossfunc = ["cos+KL"]
        hidden_layer = [512, 1024]
        hidden_2 = [128, 256, 512]
        latent_dim = [64, 96, 128]
        reconstruct_loss_weight_exp = [4, 5]
        dropout_rate = [0.25]  # encoder dropout after the first dense layer
        replicates_by_latent_dim = {
            _: range(3,5) for _ in latent_dim
            }

        multi_list = []
        for L, h1, h2, ld, rwexp, dr in product(
            lossfunc, hidden_layer, hidden_2, latent_dim, reconstruct_loss_weight_exp, dropout_rate,
        ):
            if h1<=h2 or h1<=ld or h2<=ld:
                continue
            for replicate_idx in replicates_by_latent_dim.get(ld, range(1)):
                multi_list.append((L, h1, h2, ld, rwexp, dr, replicate_idx))
        return multi_list

    with open(args.params_file, 'r') as f:
        data = json.load(f)

    if not isinstance(data, list):
        raise ValueError("Parameter JSON must contain a list of parameter combinations.")
    return [_normalise_combo(combo) for combo in data]


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def run_driver(args):
    """Top-level orchestrator: no TensorFlow import here on purpose."""
    if not os.path.exists(args.savefld):
        os.mkdir(args.savefld)

    split_path = prepare_split(args)

    multi_list = build_param_grid(args)
    with open(os.path.join(args.savefld, 'grid-search-params.json'), 'w') as f:
        json.dump([list(combo) for combo in multi_list], f, indent=2)

    try:
        checkpoint = load_checkpoint(args.savefld)
    except LegacyCheckpointError as exc:
        if args.restart_from == 1:
            print("Legacy index-based checkpoint detected; resetting it for a full rerun.")
            save_checkpoint(args.savefld, [])
            checkpoint = {'version': CHECKPOINT_VERSION, 'completed': []}
        else:
            print(f"Checkpoint error: {exc}")
            sys.exit(1)
    except (ValueError, json.JSONDecodeError) as exc:
        print(f"Checkpoint error: {exc}")
        sys.exit(1)

    completed_combos = checkpoint['completed']
    completion_mask = _completion_mask(multi_list, completed_combos)

    if args.restart_from is not None:
        if args.restart_from < 1 or args.restart_from > len(multi_list):
            print(f"--restart-from must be between 1 and {len(multi_list)} (inclusive).")
            sys.exit(1)
        start_idx = args.restart_from - 1
        completed_combos = [multi_list[i] for i in range(start_idx) if completion_mask[i]]
        save_checkpoint(args.savefld, completed_combos)
        remaining = list(range(start_idx, len(multi_list)))
        incomplete_prefix = [i + 1 for i in range(start_idx) if not completion_mask[i]]
        if incomplete_prefix:
            print(
                "WARNING: the checkpoint does not contain completed parameter tuples for "
                f"{len(incomplete_prefix)} iteration(s) before --restart-from: {incomplete_prefix}. "
                "They will not be run in this invocation."
            )
        print(f"Grid search: {len(multi_list)} total combos. Restarting from iteration "
              f"{args.restart_from}; {len(remaining)} iterations will be run.")
    else:
        remaining = [i for i, is_done in enumerate(completion_mask) if not is_done]
        print(f"Grid search: {len(multi_list)} total combos, "
              f"{sum(completion_mask)} already done, {len(remaining)} remaining.")

    this_script = os.path.abspath(__file__)

    child_env = os.environ.copy()
    child_env['PYTHONHASHSEED'] = '0'
    child_env['CUDA_VISIBLE_DEVICES'] = args.gpu
    child_env['TF_DETERMINISTIC_OPS'] = '1'      # only needed for TensorFlow < 2.9
    child_env['TF_CUDNN_DETERMINISTIC'] = '1'

    for combo_idx in remaining:
        combo_preview = tuple(multi_list[combo_idx])
        print(f"\n=== Launching subprocess for combo {combo_idx+1} of {len(multi_list)} "
              f"(seed {combo_seed(combo_preview)}) ===")
        cmd = [
            sys.executable, this_script,
            args.train,
            '-f', args.savefld,
            '-e', str(args.patience),
            '-b', str(args.batch_size),
            '-l', str(args.learning_rate),
            '-d', str(args.min_delta),
            '--monitor', args.monitor,
            '--max-epochs', str(args.max_epochs),
            '--gpu', args.gpu,
            '--split-file', split_path,
            '--worker-idx', str(combo_idx),
        ]
        if args.nondeterministic_ops:
            cmd.append('--nondeterministic-ops')
        cmd.extend(['--free-bits', str(args.free_bits)])
        if args.params_file is not None:
            cmd.extend(['-p', args.params_file])

        combo = tuple(multi_list[combo_idx])
        before_count = Counter(load_checkpoint(args.savefld)['completed'])[combo]
        result = subprocess.run(cmd, env=child_env)

        if result.returncode != 0:
            print(f"\n✗ Subprocess for combo {combo_idx+1} exited with code {result.returncode}. "
                  f"Stopping grid search. Re-run this same command to resume.")
            sys.exit(result.returncode)

        after_count = Counter(load_checkpoint(args.savefld)['completed'])[combo]
        if after_count != before_count + 1:
            print(f"\n✗ Worker exited cleanly but the completed count for combo {combo_idx+1} "
                  "did not increase by exactly one. Stopping.")
            sys.exit(1)

    final_mask = _completion_mask(multi_list, load_checkpoint(args.savefld)['completed'])
    still_missing = [i + 1 for i, is_done in enumerate(final_mask) if not is_done]
    if still_missing:
        print(f"\nRequested iterations completed, but {len(still_missing)} current-grid "
              f"iteration(s) remain incomplete: {still_missing}")
    else:
        print("\nAll parameter combinations have been completed!")


# ---------------------------------------------------------------------------
# Worker
# ---------------------------------------------------------------------------

def run_worker(args):
    """Train exactly ONE combo (args.worker_idx) on the train rows, then exit."""
    os.environ['CUDA_VISIBLE_DEVICES'] = args.gpu
    os.environ.setdefault('TF_DETERMINISTIC_OPS', '1')
    os.environ.setdefault('TF_CUDNN_DETERMINISTIC', '1')

    if os.environ.get('PYTHONHASHSEED') != '0':
        print("WARNING: PYTHONHASHSEED is not '0'. Launch through the driver, which sets it "
              "for every subprocess.")

    import gc
    import socket
    import inspect
    import names_generator
    import numpy as np
    import pandas as pd
    import tensorflow as tf
    from tensorflow.keras import optimizers
    # _reconstruction_metrics is the same deterministic metric as the model ranking,
    # so early stopping on val_cos_observed and selection in VAE_validation.py agree.
    from vae import VAE_bilayer, _reconstruction_metrics
    from datetime import datetime

    for gpu in tf.config.list_physical_devices('GPU'):
        tf.config.experimental.set_memory_growth(gpu, True)

    multi_list = build_param_grid(args)
    combo_idx = args.worker_idx
    if combo_idx < 0 or combo_idx >= len(multi_list):
        print(f"Internal worker index {combo_idx} out of range (0..{len(multi_list)-1})")
        sys.exit(1)

    combo = _normalise_combo(multi_list[combo_idx])
    seed = combo_seed(combo)
    set_seed(seed, deterministic_ops=not args.nondeterministic_ops)
    print(f"Seed {seed}, derived from parameter tuple {list(combo)}")

    # 1. Load data and split
    Input = pd.read_pickle(args.train)
    Input.index = Input.index.astype(str)
    n_missing = int(Input.isna().sum().sum())
    print(f"Input shape: {Input.shape}; missing entries {n_missing/Input.size:.1%} (filled with 0)")

    if not args.split_file:
        print("Internal error: the worker needs --split-file (the driver always passes it).")
        sys.exit(1)
    split = pd.read_csv(args.split_file).set_index('node')
    if set(split.index) != set(Input.index):
        print(f"✗ {args.split_file} does not list exactly the rows of the input matrix.")
        sys.exit(1)
    label = split.loc[Input.index, 'split'].to_numpy()
    x_all = Input.fillna(0).values
    mask_all = Input.notna().values
    rows = {s: np.flatnonzero(label == s) for s in SPLITS}
    print("Rows per set: " + ", ".join(f"{s} {len(rows[s]):,}" for s in SPLITS))

    original_path = os.path.join(args.savefld, 'original.pkl.gz')
    if not os.path.exists(original_path):
        Input.to_pickle(original_path, compression='gzip')

    L, h1, h2, ld, rwexp, dropout, replicate_idx = unpack_combo(combo)
    print(f"\n\nTraining VAE combo {combo_idx+1} of {len(multi_list)}: loss={L}, hidden1={h1}, "
          f"hidden2={h2}, latent_dim={ld}, rec_weight_exp={rwexp}, dropout={dropout}, "
          f"replicate={replicate_idx+1}\n")
    print(f"free_bits = {args.free_bits}; early stopping on {args.monitor}, patience {args.patience}")

    vae = VAE_bilayer(
        original_dim=Input.shape[1],
        hidden_dim1=h1,
        hidden_dim2=h2,
        latent_dim=ld,
        loss_type=L,
        rec_weight=10 ** rwexp,
        free_bits=args.free_bits,
        dropout_rate=dropout,
    )
    vae.compile(optimizer=optimizers.Adam(learning_rate=args.learning_rate))

    batch_size = args.batch_size
    train_np = x_all[rows['train']]
    train_ds = tf.data.Dataset.from_tensor_slices(train_np).shuffle(
        buffer_size=len(train_np), seed=seed, reshuffle_each_iteration=True,
    ).batch(batch_size)
    val_ds = tf.data.Dataset.from_tensor_slices(x_all[rows['val']]).batch(batch_size)

    class ValCosineObserved(tf.keras.callbacks.Callback):
        """Add the deterministic validation cosine over observed entries to the epoch logs.

        Listed before EarlyStopping, which reads the same logs dict, so it can be
        monitored. Keras appends its History callback last, so the value also
        ends up in history.csv.
        """
        def __init__(self, x, mask):
            super().__init__()
            self.x, self.mask = x, mask

        def on_epoch_end(self, epoch, logs=None):
            if logs is not None:
                m = _reconstruction_metrics(self.model, self.x, self.mask, batch_size)
                logs['val_cos_observed'] = m['cos_observed']

    val_cos = ValCosineObserved(x_all[rows['val']], mask_all[rows['val']])
    mode = 'min' if args.monitor == 'val_loss' else 'max'
    early_stopping = tf.keras.callbacks.EarlyStopping(
        monitor=args.monitor, mode=mode,
        patience=args.patience, verbose=1, min_delta=args.min_delta,
        restore_best_weights=True,
    )
    history = vae.fit(
        train_ds,
        epochs=args.max_epochs,
        batch_size=None,
        validation_data=val_ds,
        callbacks=[val_cos, early_stopping],
    )

    # 2. Final metrics on every set. evaluate() samples z (stochastic, same
    # quantity as the training loss); the deterministic metrics decode mu over
    # observed entries. The test set is evaluated here for the first and only time.
    final = {}
    for s in SPLITS:
        idx = rows[s]
        ds = tf.data.Dataset.from_tensor_slices(x_all[idx]).batch(batch_size)
        ev = vae.evaluate(ds, return_dict=True, verbose=0)
        det = _reconstruction_metrics(vae, x_all[idx], mask_all[idx], batch_size)
        # pearson_observed is left to VAE_validation.py.
        final[s] = {**{k: float(v) for k, v in ev.items()},
                    **{k: float(v) for k, v in det.items() if k != 'pearson_observed'}}
    print("\nFinal metrics (test is for reporting only, never for selection):")
    for s in SPLITS:
        print(f"  {s:<5}  loss {final[s]['loss']:.6g}  rec_raw {final[s]['rec_raw']:.6g}  "
              f"kl_raw {final[s]['kl_raw']:.6g}  cos_observed {final[s]['cos_observed']:.6f}")
    print(f"Parameters: {L}, {h1}, {h2}, {ld}, {rwexp}, dropout={dropout}, replicate={replicate_idx+1}")

    # Keras refuses save_weights() on a subclassed model it considers unbuilt.
    vae.build(input_shape=(None, Input.shape[1]))
    stem ='{ts}-s{seed}-{name}'.format(
        ts=datetime.now().strftime('%Y%m%d-%H%M'),
        seed=seed,
        name=names_generator.generate_name(),
    )
    savefld = unique_model_dir(args.savefld, stem)
    vae.save(savefld, save_weights_only=True)
    shutil.copyfile(args.split_file, os.path.join(savefld, SPLIT_NAME))
    hist = pd.DataFrame(history.history)
    hist.index.name = 'epoch'
    hist.to_csv(os.path.join(savefld, 'history.csv'))

    try:
        gpu_details = [
            tf.config.experimental.get_device_details(d).get('device_name', d.name)
            for d in tf.config.list_physical_devices('GPU')
        ]
    except Exception:
        gpu_details = [d.name for d in tf.config.list_physical_devices('GPU')]

    best_epoch = getattr(early_stopping, 'best_epoch', None)
    provenance = {
        'seed': seed,
        'seed_source': 'sha256 of the parameter tuple',
        'model_folder': os.path.basename(savefld),
        'parameter_tuple': list(combo),
        'parameters': {
            'loss_type': L,
            'hidden_dim1': h1,
            'hidden_dim2': h2,
            'latent_dim': ld,
            'rec_weight_exp': rwexp,
            'rec_weight': 10 ** rwexp,
            'dropout_rate': dropout,
            'replicate_idx': replicate_idx,
        },
        'free_bits': args.free_bits,
        'input_file': os.path.abspath(args.train),
        'input_sha256': file_sha256(args.train),
        'input_shape': list(Input.shape),
        'n_missing': n_missing,
        'missing_value_handling': 'filled with 0; loss over all features',
        'split': {
            'file': os.path.abspath(args.split_file),
            'sha256': file_sha256(args.split_file),
            'rows': {s: int(len(rows[s])) for s in SPLITS},
            'proteins': {s: int(split.loc[Input.index[rows[s]], 'protein'].nunique()) for s in SPLITS},
            'used_for': {'train': 'gradient updates',
                         'val': f'early stopping ({args.monitor}) and model selection',
                         'test': 'final reporting only'},
        },
        'learning_rate': args.learning_rate,
        'batch_size': args.batch_size,
        'patience': args.patience,
        'min_delta': args.min_delta,
        'monitor': args.monitor,
        'max_epochs': args.max_epochs,
        'epochs_run': len(history.history['loss']),
        'best_epoch': None if best_epoch is None else int(best_epoch),
        'stopped_epoch': int(early_stopping.stopped_epoch),
        'hit_epoch_cap': len(history.history['loss']) >= args.max_epochs,
        'restore_best_weights': True,
        'final_metrics': final,
        'weights_sha256': weights_fingerprint(vae),
        'deterministic_ops': not args.nondeterministic_ops,
        'environment': {
            'PYTHONHASHSEED': os.environ.get('PYTHONHASHSEED'),
            'CUDA_VISIBLE_DEVICES': os.environ.get('CUDA_VISIBLE_DEVICES'),
            'TF_DETERMINISTIC_OPS': os.environ.get('TF_DETERMINISTIC_OPS'),
            'TF_CUDNN_DETERMINISTIC': os.environ.get('TF_CUDNN_DETERMINISTIC'),
        },
        'hardware': {
            'hostname': socket.gethostname(),
            'gpu_devices': gpu_details,
        },
        'code': {
            **git_provenance(),
            'script': os.path.abspath(__file__),
            'script_sha256': file_sha256(os.path.abspath(__file__)),
            'vae_module': os.path.abspath(inspect.getfile(VAE_bilayer)),
            'vae_module_sha256': file_sha256(inspect.getfile(VAE_bilayer)),
        },
        'versions': {
            'python': sys.version.split()[0],
            'tensorflow': tf.__version__,
            'keras': tf.keras.__version__,
            'numpy': np.__version__,
            'pandas': pd.__version__,
        },
        'command': ' '.join(sys.argv),
        'timestamp': datetime.now().isoformat(timespec='seconds'),
    }
    with open(os.path.join(savefld, 'provenance.json'), 'w') as fh:
        json.dump(provenance, fh, indent=2)
    print(f"Weights fingerprint: {provenance['weights_sha256']}")
    if provenance['hit_epoch_cap']:
        print(f"WARNING: training reached the epoch cap ({args.max_epochs}) without early stopping.")

    del vae, train_ds, val_ds
    tf.keras.backend.clear_session()
    _ = gc.collect()

    checkpoint = load_checkpoint(args.savefld)
    completed_combos = checkpoint['completed']
    completed_combos.append(tuple(multi_list[combo_idx]))
    save_checkpoint(args.savefld, completed_combos)
    print(f"\n✓ Completed combo {combo_idx+1}. Parameter tuple checkpointed.")
    sys.exit(0)


if __name__ == '__main__':
    args = parse_cli()
    if args.worker_idx is None:
        run_driver(args)
    else:
        run_worker(args)
