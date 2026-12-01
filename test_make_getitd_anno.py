import subprocess
import sys
from pathlib import Path

import pytest

# Requires network access: the script fetches FLT3 from the UCSC REST API.

ANNO_DIR = Path(__file__).resolve().parent / "anno"
SCRIPT = ANNO_DIR / "make_getitd_anno.py"


@pytest.fixture(scope="module")
def hg19_outputs(tmp_path_factory):
    """Run the script with the settings that reproduce the original
    amplicon: hg19, 1 bp of intron 13 before exon 14, none after exon 15."""
    prefix = tmp_path_factory.mktemp("anno") / "hg19"
    subprocess.run(
        [sys.executable, str(SCRIPT), "--build", "hg19",
         "--padding-5p", "1", "--padding-3p", "0", "--out-prefix", str(prefix)],
        check=True,
    )
    return Path(f"{prefix}_reference.txt"), Path(f"{prefix}_anno.tsv")


def test_recreates_amplicon_kayser_tsv(hg19_outputs):
    _, anno = hg19_outputs
    assert anno.read_text() == (ANNO_DIR / "amplicon_kayser.tsv").read_text()


def test_recreates_amplicon_txt(hg19_outputs):
    # the original is lowercase; getITD uppercases the reference on load
    reference, _ = hg19_outputs
    assert reference.read_text().strip().upper() == (ANNO_DIR / "amplicon.txt").read_text().strip().upper()
