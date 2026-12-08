"""End-to-end tests that run getitd.py on paired FASTQ files.

The amplicon case runs the README example (test/test_R1.fastq, test/test_R2.fastq)
against the original amplicon annotation.

The hybrid capture case uses local, uncommitted data described by the same
config as profile_getitd.sh (profile_getitd.local.conf, or $PROFILE_CONFIG;
see profile_getitd.hybrid.conf.example). FASTQ files are read from the
config's dataset_dir, else from test/data/$GETITD_HC_DATASET (default
1pct_flt3_filtered); $GETITD_HC_DATASET is also passed to the config as
$dataset. The case is skipped when the config or data are missing.

Run both with:  python -m pytest test_getitd_e2e.py -v
"""

import csv
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO_DIR = Path(__file__).resolve().parent
GETITD = REPO_DIR / "getitd.py"
WORKERS = "4"
FINAL_ITDS = "itds_collapsed-is-same_is-similar_is-close_is-same_trailing_hc.tsv"

# profile_getitd.sh uses these when the config defines no getitd_args array.
DEFAULT_HC_ARGS = [
    "-min_read_copies", "1",
    "-require_indel_free_primers", "False",
    "-infer_sense_from_alignment", "True",
    "-library_type", "hybrid",
    "-log_alignment_progress", "True",
]


def run_getitd(workdir, reference, anno, sample_id, r1, r2, extra_args=()):
    """Run getITD in workdir and return its sample output directory."""
    command = [
        sys.executable, str(GETITD),
        "-reference", str(reference), "-anno", str(anno), "-nkern", WORKERS,
        *extra_args, sample_id, str(r1), str(r2),
    ]
    result = subprocess.run(
        command, cwd=workdir, capture_output=True, text=True,
        env={**os.environ, "MPLBACKEND": "Agg"},
    )
    assert result.returncode == 0, (
        f"getITD exited with {result.returncode}\n"
        f"STDOUT:\n{result.stdout[-5000:]}\nSTDERR:\n{result.stderr[-5000:]}"
    )
    outdir = Path(workdir) / f"{sample_id}_getitd"
    # README: config and stats files exist for all samples.
    for name in ("config.txt", "stats.txt"):
        assert (outdir / name).is_file(), f"missing {name} in {outdir}"
    return outdir


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_hc_config():
    """Source the profiler's bash config and return its settings."""
    config = Path(os.environ.get("PROFILE_CONFIG", REPO_DIR / "profile_getitd.local.conf"))
    if not config.is_file():
        pytest.skip(f"hybrid capture config not found: {config} "
                    "(copy profile_getitd.hybrid.conf.example)")
    dataset = os.environ.get("GETITD_HC_DATASET", "1pct_flt3_filtered")
    # Provide the variables the profiler exposes to its config, then print each
    # setting NUL-terminated, then getitd_args one element per field.
    script = r'''
set -eu
repo_dir="$2"
dataset="$3"
source "$1"
printf '%s\0' "${forward_filename:-}" "${reverse_filename:-}" "${annotation:-}" \
    "${reference:-}" "${sample_id:-}" "${dataset_dir:-}"
if declare -p getitd_args > /dev/null 2>&1; then
    printf 'yes\0'
    printf '%s\0' ${getitd_args[@]+"${getitd_args[@]}"}
else
    printf 'no\0'
fi
'''
    result = subprocess.run(["bash", "-c", script, "bash", str(config), str(REPO_DIR), dataset],
                            capture_output=True, text=True)
    assert result.returncode == 0, f"cannot source {config}:\n{result.stderr}"
    fields = result.stdout.split("\0")[:-1]
    forward, reverse, annotation, reference, sample_id, dataset_dir, has_args = fields[:7]
    for name, value in (("forward_filename", forward), ("reverse_filename", reverse),
                        ("annotation", annotation), ("sample_id", sample_id)):
        assert value, f"missing {name} in {config}"
    args = fields[7:] if has_args == "yes" else DEFAULT_HC_ARGS
    for flag in ("-reference", "-anno", "-nkern"):
        assert flag not in args, f"do not set {flag} in getitd_args; the test sets it"
    return {
        "dataset_dir": Path(dataset_dir) if dataset_dir else REPO_DIR / "test" / "data" / dataset,
        "forward_filename": forward,
        "reverse_filename": reverse,
        "annotation": Path(annotation),
        "reference": Path(reference) if reference else REPO_DIR / "anno" / "amplicon.txt",
        "sample_id": sample_id,
        "args": args,
    }


def test_amplicon_readme_example(tmp_path):
    outdir = run_getitd(
        tmp_path,
        REPO_DIR / "anno" / "amplicon.txt",
        REPO_DIR / "anno" / "amplicon_kayser.tsv",
        "test",
        REPO_DIR / "test" / "test_R1.fastq",
        REPO_DIR / "test" / "test_R2.fastq",
    )

    stats = (outdir / "stats.txt").read_text()
    for line in (
        "Number of total reads: 5000",
        "Number of unique reads with at least 2 copies: 170",
        "44 ITDs were found",
        "1 itds remain after filtering!",
    ):
        assert line in stats

    itds = read_tsv(outdir / FINAL_ITDS)
    assert len(itds) == 1
    itd = itds[0]
    assert itd["length"] == "21"
    assert itd["start"] == "72"
    assert itd["seq"] == "TTGATTTCAGAGAATATGAAT"
    assert itd["counts"] == "1377"
    assert itd["insertion_site_domain"] == "exon14_JMD_zipperMotif"


def test_hybrid_capture_local_data(tmp_path):
    config = load_hc_config()
    dataset_dir = config["dataset_dir"]
    r1 = dataset_dir / config["forward_filename"]
    r2 = dataset_dir / config["reverse_filename"]
    for path in (r1, r2):
        if not path.is_file():
            pytest.skip(f"hybrid capture FASTQ not found: {path}")
    for path in (config["annotation"], config["reference"]):
        assert path.is_file(), f"cannot read {path}"

    outdir = run_getitd(tmp_path, config["reference"], config["annotation"],
                        config["sample_id"], r1, r2, config["args"])

    stats = (outdir / "stats.txt").read_text()
    assert "-- Looking for insertions & ITDs --" in stats
    # ITD tables are only written when ITDs are found; when present they must parse.
    final_itds = outdir / FINAL_ITDS
    if final_itds.exists():
        for itd in read_tsv(final_itds):
            assert int(itd["length"]) > 0
