"""Literature search on the networks of the grid trained without FFPE projects (2026-11-27-noffpe2).

    python run_literature.py reference        # reference model wonderful_greider (default)
    python run_literature.py baseline         # cosine on the input matrix itself, no VAE
    python run_literature.py detection-only   # cosine on the binary detection matrix, no VAE

Each run calls uniprot_literature_search.run_network with the settings of the earlier final
network: Swiss-Prot 2026_03, detection counts from the grid's original.pkl.gz, 1,000
permutations, at most 200,000 pairs per test, seed 42. Outputs go to a subfolder of this folder
named after the run. reference_extras.py adds the follow-up tables.
"""
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import uniprot_literature_search as uls  # noqa: E402

# Paths are relative to the repository root, two levels above this folder. Swiss-Prot 2026_03 is
# expected in the repository root; it is parsed once into _shared/ and only read again if that
# cache is deleted.
ROOT = HERE.parents[1]
VAE = ROOT / "2-VAE-code"
GRID = VAE / "2026-11-27-noffpe2"
REF = GRID / "64d-REF/20261127-1955-s546501087-wonderful_greider"
DET = VAE / "2026-11-27-noffpe-detection-only"
SPROT = ROOT / "uniprot_2026_03_sprot.dat.gz"

TARGETS = {
    "reference": dict(name="20261127 noffpe wonderful_greider cosine",
                      associations=REF / "20261127-2238-wonderful_greider-cosine-gaussian-snr1.parquet",
                      network=REF / "20261127-cosine-filtered-distances.csv",
                      clusters=REF / "20261127-cosine-Leiden-clusters.csv"),
    "baseline": dict(name="20261128 noffpe baseline cosine",
                     associations=GRID / "20261128-1043-baseline-original-cosine-zero-gaussian.parquet",
                     network=GRID / "From-baseline-cosine-filtered-distances.csv",
                     clusters=GRID / "From-baseline-cosine-Leiden-clusters.csv"),
    "detection-only": dict(name="20261128 noffpe detection-only cosine",
                           associations=DET / "20261128-1615-baseline-detection-cosine-zero-gaussian.parquet",
                           network=DET / "detection-only-cosine-filtered-distances.csv",
                           clusters=DET / "detection-only-cosine-Leiden-clusters.csv"),
}


def run_dir(target: str) -> pathlib.Path:
    return uls.run_dir(HERE, TARGETS[target]["name"])


if __name__ == "__main__":
    t = dict(TARGETS[sys.argv[1] if len(sys.argv) > 1 else "reference"])
    uls.run_network(t.pop("name"), **t, detection=GRID / "original.pkl.gz", sprot=SPROT,
                    score_col="cosine", work_dir=HERE, n_perm=1000, max_sample=200_000, seed=42)
