import getitd
import pytest
import random
import itertools
import os
import tempfile
from unittest.mock import patch

config = {}
config["SAMPLE"] = "testtesttest"
config["OUT_DIR"] = "."
config["OUT_NEEDLE"] = "."

config["MIN_BQS"] = 30
config["REF"] = "GCAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAGGTACTAGGATCAGGTGCTTTTGGAAAAGTGATGAACGCAACAGCTTATGGAATTAGCAAAACAGGAGTCTCAATCCAGGTTGCCGTCAAAATGCTGAAAG"
config["TECH"] = "ILLUMINA"
config["INFER_SENSE_FROM_ALIGNMENT"] = False
config["NKERN"] = 14

config["COST_MATCH"] = 5
config["COST_MISMATCH"] = -15
config["COST_ALIGNED"] = {(c1, c2): getitd.get_alignment_score(c1, c2, config) for c1, c2 in itertools.combinations_with_replacement(["A","T","G","C","Z","N"], 2)}
config["COST_GAPOPEN"] = -36
#config["COST_GAPOPEN"] = -41
config["COST_GAPEXTEND"] = -0.5
config["MIN_SCORE_INSERTS"] = 0.5
config["MIN_SCORE_ALIGNMENTS"] = 0.5

config["MIN_READ_LENGTH"] = 100
config["MIN_READ_COPIES"] = 2
config["MIN_TOTAL_READS"] = 1
config["MIN_UNIQUE_READS"] = 2
config["MIN_VAF"] = 0.001
config["MIN_INSERT_SEQ_LENGTH"] = 6

config["ANNO_FILE"] = "./anno/amplicon_kayser.tsv"
config["ANNO"] = getitd.read_annotation(config["ANNO_FILE"])
config["DOMAINS"] = getitd.get_domains(config["ANNO"])

config["MAX_TRAILING_BP"] = 0

getitd.config = {}
for key in config:
    getitd.config[key] = config[key]

print(config)
print(getitd.config)

def simulate_read(ref, length, sense):
    return getitd.Read(
            seq = config["REF"][::sense][0:length][::sense],
            sense = sense
            )

def add_substitution(read):
    site = random.randrange(read.length)
    read.seq[site] = random.choice(["A","T","C","G"])
    return read
    
def add_itd(seq, site, length):
    print(seq)
    print(seq[0:site] + 2* seq[site:site+length] + seq[site+length:])



def test_vaf_to_ar_50():
    assert getitd.vaf_to_ar(50) == 1

def test_vaf_to_ar_20():
    assert getitd.vaf_to_ar(20) == 1/4

def test_vaf_to_ar_0():
    assert getitd.vaf_to_ar(0) == 0

def test_vaf_to_ar_100():
    assert getitd.vaf_to_ar(100) == -1



def test_ar_to_vaf_0():
    assert getitd.ar_to_vaf(0) == 0

def test_ar_to_vaf_1():
    assert getitd.ar_to_vaf(1) == 50

def test_ar_to_vaf_one_fourth():
    assert getitd.ar_to_vaf(1/4) == 20



def test_get_number_of_digits_0():
    assert getitd.get_number_of_digits(0) == 1

def test_get_number_of_digits_2():
    assert getitd.get_number_of_digits(2) == 1

def test_get_number_of_digits_1340():
    assert getitd.get_number_of_digits(1340) == 4



def test_flatten_list():
    assert getitd.flatten_list([[1],[2,3]]) == [1,2,3]
    assert getitd.flatten_list([[[1]], [2,3]]) == [[1], 2,3]



def test_connect_bases_same():
    assert getitd.connect_bases("A","A") == "|"
    assert getitd.connect_bases("T","T") == "|"
    assert getitd.connect_bases("C","C") == "|"
    assert getitd.connect_bases("G","G") == "|"

def test_connect_bases_gap():
    assert getitd.connect_bases("A","-") == " "
    assert getitd.connect_bases("T","-") == " "
    assert getitd.connect_bases("-","C") == " "
    assert getitd.connect_bases("-","G") == " "

def test_connect_bases_different():
    assert getitd.connect_bases("A","T") == "."
    assert getitd.connect_bases("T","C") == "."
    assert getitd.connect_bases("C","G") == "."
    assert getitd.connect_bases("G","A") == "."
   
   
   
def test_align_ref():
    read = getitd.Read(config["REF"])
    read_aligned = getitd.Read.align(read, config=config) 
    assert read_aligned.al_seq == config["REF"]
    assert read_aligned.al_ref == config["REF"]
    assert read_aligned.al_score == getitd.get_min_score(read.seq, config["REF"], 1)


def test_local_alignment_tuple_preserves_pairwise2_overhang_format():
    seq1 = "AACCGGTT"
    seq2 = "CCGG"
    alignment = getitd._make_aligner(config, mode="local").align(seq1, seq2)[-1]

    formatted = getitd._local_alignment_to_tuple(alignment, seq1, seq2)

    assert formatted[0] == "AACCGGTT"
    assert formatted[1] == "--CCGG--"
    assert len(formatted[0]) == len(formatted[1])
    assert formatted[2] == alignment.score
    assert formatted[3] == 2
    assert formatted[4] == 6


def test_local_alignment_tuple_keeps_query_row_index_distinct_from_begin():
    seq1 = "AACCGGTT"
    seq2 = "CCGG"
    alignment = getitd._make_aligner(config, mode="local").align(seq1, seq2)[-1]

    formatted = getitd._local_alignment_to_tuple(alignment, seq1, seq2)

    assert formatted[3] == 2
    assert getitd.get_first_aligned_bp_index(formatted[0]) == 0


def test_local_alignment_tuple_formats_internal_gap_and_unequal_overhangs():
    seq1 = "TACGTACTGACGATTTTTGATCCAGTGCATA"
    seq2 = "GGGACGTACTGACGAGATCCAGTGCATCCC"
    alignment = getitd._make_aligner(config, mode="local").align(seq1, seq2)[-1]

    formatted = getitd._local_alignment_to_tuple(alignment, seq1, seq2)

    assert formatted[0] == "--TACGTACTGACGATTTTTGATCCAGTGCATA--"
    assert formatted[1] == "GGGACGTACTGACGA-----GATCCAGTGCATCCC"
    assert len(formatted[0]) == len(formatted[1])
    assert formatted[2:] == (82.0, 3, 32)


def test_local_alignment_tuple_tracks_unscored_insert_prefix():
    seq1 = "AACCGGTT"
    seq2 = "TTCCGGAA"
    alignment = getitd._make_aligner(config, mode="local").align(seq1, seq2)[-1]

    formatted = getitd._local_alignment_to_tuple(alignment, seq1, seq2)

    assert getitd.get_first_aligned_bp_index(formatted[0]) == 0
    assert formatted[3] == max(int(alignment.coordinates[0, 0]),
                               int(alignment.coordinates[1, 0]))


def test_align_empty_read_returns_unaligned_read():
    read = getitd.Read("")

    aligned_read = read.align(config)

    assert aligned_read is read
    assert aligned_read.al_score is None


def test_unique_reads_can_be_aligned():
    reads = [getitd.Read(seq=config["REF"][0:250], sense=1, index=i) for i in range(2)]

    unique_reads = getitd.get_unique_reads(reads)

    assert len(unique_reads) == 1
    assert unique_reads[0].counts == 2
    assert unique_reads[0].align(config).al_score is not None


def test_empty_insert_is_not_similar_to_nonempty_insert():
    empty_insert = getitd.Insert("", 0, -1, 1)
    nonempty_insert = getitd.Insert("A", 0, 0, 1)

    assert not empty_insert.is_similar_to(nonempty_insert, config)


def test_align_wt_R1():
    read = getitd.Read(config["REF"][0:250])
    read_aligned = getitd.Read.align(read, config=config) 
    assert read_aligned.al_seq == read.seq + "-" * (len(config["REF"]) - read.length)
    assert read_aligned.al_ref == config["REF"]
    assert read_aligned.al_score == getitd.get_min_score(read.seq, config["REF"], 1)


def test_align_wt_R1_with_5prime_insert():
    insert = "AAAA"
    read = getitd.Read(seq = insert + config["REF"][0:(250 - len(insert))])
    read_aligned = getitd.Read.align(read, config=config) 
    assert read_aligned.al_seq == read.seq + "-" * (len(config["REF"]) - read.length + len(insert))
    assert read_aligned.al_ref == "-" * len(insert) + config["REF"]
    assert read_aligned.al_score == getitd.get_min_score(read.seq[len(insert):], config["REF"], 1)



def test_alignment_progress_option_defaults_off_and_can_be_enabled():
    with patch("sys.argv", ["getitd.py", "sample", "reads.fastq"]):
        default_config = getitd.parse_config_from_cmdline({})
    assert default_config["LOG_ALIGNMENT_PROGRESS"] == 0

    with patch("sys.argv", ["getitd.py", "sample", "reads.fastq", "-log_alignment_progress", "True"]):
        enabled_config = getitd.parse_config_from_cmdline({})
    assert enabled_config["LOG_ALIGNMENT_PROGRESS"] == 1


def test_align_writes_start_and_done_progress_events():
    with tempfile.TemporaryDirectory() as output_dir:
        progress_file = os.path.join(output_dir, "alignment-progress.tsv")
        progress_config = dict(config)
        progress_config["LOG_ALIGNMENT_PROGRESS"] = 1
        progress_config["ALIGNMENT_PROGRESS_FILE"] = progress_file
        read = getitd.Read(config["REF"])
        read.alignment_id = 7

        aligned_read = read.align(progress_config)

        with open(progress_file) as log_file:
            events = [line.rstrip("\n").split("\t") for line in log_file]

    assert [event[3] for event in events] == ["START", "DONE"]
    assert all(event[2] == "7" for event in events)
    assert events[1][7] == "True"
    assert aligned_read.al_score is not None


def test_align_does_not_write_progress_when_disabled():
    with tempfile.TemporaryDirectory() as output_dir:
        progress_file = os.path.join(output_dir, "alignment-progress.tsv")
        progress_config = dict(config)
        progress_config["LOG_ALIGNMENT_PROGRESS"] = 0
        progress_config["ALIGNMENT_PROGRESS_FILE"] = progress_file
        getitd.Read(config["REF"]).align(progress_config)

        assert not os.path.exists(progress_file)


##############################
##  RUN 1

def test_molm_21bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAGG").align(config).get_ref_span().get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 21
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["598", "599"]
    itd.annotate_domains(config["DOMAINS"])
    assert itd.domains[-1] == "exon14_JMD_zipperMotif"

def test_molm_21bp_02():
    read = getitd.Read(seq="AAAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAGG").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 21
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["598", "599"]
    itd.annotate_domains(config["DOMAINS"])
    assert itd.domains[-1] == "exon14_JMD_zipperMotif"


def test_1610_9263_90bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTT").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 90
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in [".", "612", "613"]
    itd.annotate_domains(config["DOMAINS"])
    assert "TKD1_beta1Sheet" in itd.domains[-1] or "intron14" in itd.domains[-1]




def test_1610_9263_78bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAATGGGCTGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTC").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 78
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "602"
    itd.annotate_domains(config["DOMAINS"])
    assert itd.domains[-1] == "exon14_JMD_zipperMotif"



def test_1610_9181_174bp():
    read = getitd.Read(seq="AACATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAGGTACTAGGATCACCTTCTGATT").align(config).get_ref_span()
    read.print()
    inserts = read.get_inserts(config)
    print(inserts)
    assert len(inserts) == 1
    insert = inserts[0]
    insert.print()
    assert (insert.length - 174) <= 4
    itd = insert.get_itd(config)
    assert (itd.fix_trailing_length().length - 174 <= 4)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "618" or itd.insertion_site_protein_as == "619"
    itd.annotate_domains(config["DOMAINS"])
    assert itd.domains[-1] == "exon15_TKD1_nucleotideBindingLoop"


def test_1610_9181_174bp_02():
    read = getitd.Read(seq="GCAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAGGTACTAGGATCACCTTCTGATT").align(config).get_ref_span()
    read.print()
    inserts = read.get_inserts(config)
    print(inserts)
    assert len(inserts) == 1
    insert = inserts[0]
    insert.print()
    assert (insert.length - 174) <= 4
    itd = insert.get_itd(config)
    assert (itd.fix_trailing_length().length - 174 <= 4)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "618" or itd.insertion_site_protein_as == "619"
    itd.annotate_domains(config["DOMAINS"])
    assert itd.domains[-1] == "exon15_TKD1_nucleotideBindingLoop"



def test_1610_9181_45bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTGGGGTGGAACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTAC").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 45
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "594"
    itd.annotate_domains(config["DOMAINS"])
    assert itd.domains[-1] == "exon14_JMD_zipperMotif"



def test_1610_9181_27bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCCCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAACCAGAAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 27
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "603"
    itd.annotate_domains(config["DOMAINS"])
    assert itd.domains[-1] == "exon14_JMD_zipperMotif"



def test_1610_6948_54bp():
    read = getitd.Read(seq="AAAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAAT").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 54
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "594"
    itd.annotate_domains(config["DOMAINS"])
    assert itd.domains[-1] == "exon14_JMD_zipperMotif"


def test_1610_8230_9bp():
    read = getitd.Read(seq="AACAATCTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATGGCTTCATTATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAGGTACTAGGATCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 9
    itd = insert.get_itd(config)
    assert itd is None



##############################
##  RUN 2

def test_1610_111_60bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCT").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 60
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["613", "."]


def test_1610_111_39bp():
    read = getitd.Read(seq="AGCAATTTAGGTATGAAAGCCAGCTACAGATGGCACAGGCGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 39
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "596"


def test_1610_14_21bp():
    read = getitd.Read(seq="AAGCAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 21
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["600", "601"]


def test_1610_14_21bp_02():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 21
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["600", "601"]


def test_1610_150_93bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 93
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["611", "612"]


def test_1610_150_36bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAGGGCGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTT").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 36
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "596"


def test_1610_189_87bp():
    read = getitd.Read(seq="AGAAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATCCCACCGGGTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGATTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTG").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 87
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["609", "610"]


def test_1610_189_87bp_02():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATCCCACCGGGTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTG").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 87
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["609", "610"]


def test_1610_189_87bp_03():
    read = getitd.Read(seq="AGAAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATCCCACCGGGTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGATTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 87
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["609", "610"]


def test_1610_232_42bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTGGTCCCTTCCTTAGTGAAGGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 42
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "590"


def test_1610_232_60bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAGCCACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCACCATTTCTTTTCCATTGGAAAATCT").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 60
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "598"


def test_1610_232_60bp_02():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAGCCACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCT").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 60
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "598"


def test_1610_264_198bp():
    read = getitd.Read(seq="ACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAGCCACAGGTGACCGGCTCCTCAA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    itd = insert.get_itd(config)
    assert itd is not None
    assert abs(itd.fix_trailing_length().length - 198) <= 1
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["614", "615"]


def test_1610_264_198bp_02():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAGCCACAGGTGACCGGCTCCTCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    itd = insert.get_itd(config)
    assert itd is not None
    assert abs(itd.fix_trailing_length().length - 198) <= 1
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["614", "615"]

def test_1610_264_198bp_03():
    read = getitd.Read(seq="AGCAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAGGCACTAGGGACCGGCGCCTTA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.trailing == True
    itd = insert.get_itd(config)
    assert itd is not None
    assert abs(itd.fix_trailing_length().length - 198) <= 1
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["614", "615"]


def test_1610_38_42bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAACCTTTTCCACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGAACTCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 42
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "602"


def test_1610_38_42bp_02():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAACCTTTTCCACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 42
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "602"


def test_1610_38_42bp_03():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAACCTTTTCCACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGAACTCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 42
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "602"


def test_1610_7_72bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCC").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 72
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["606", "607"]


def test_1610_7_72_02():
    read = getitd.Read(seq="AGAAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCC").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 72
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["606", "607"]


def test_1610_76_21bp():
    read = getitd.Read(seq="AAAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACCCACCATTTGTCTTTCCAGGGAAGG").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 21
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["601", "602"]


def test_1610_76_69bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATT").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 69
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["596", "597"]


def test_1610_76_21bp_02():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAG").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 21
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["601", "602"]


##############################
##  RUN 3

def test_1610_145_27bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 27
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "608"


def test_1610_42_27bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATCCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 27
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "599"

def test_1610_54_36bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTT").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 36
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["608", "609"]

def test_1610_89_45bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGACCTCCTCGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTAC").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 45
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "598"



##############################
##  RUN 6/7

def test_pl21_126bp():
    read = getitd.Read(seq="ACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTTCAAATCGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATT").align(config).get_ref_span()
    read.print()
    read.al_file = "pl21.txt"
    read.print_alignment(config)
    inserts = read.get_inserts(config)
    print(inserts)
    assert len(inserts) == 1
    insert = inserts[0]
    insert.print()
    itd = insert.get_itd(config)
    itd.print()
    itd = itd.prep_for_save(config)
    itd.print()
    itd.reads[0].print()
    assert itd is not None
    assert abs(itd.fix_trailing_length().length - 126) <= 1

def maybe_test_pl21_126bp_artificial():
    read = getitd.Read(seq="ACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTTCAAATCGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTXXXXXXGGAGTTTCCAAGAGAAAATT").align(config).get_ref_span()
    read.print()
    read.al_file = "pl21_artificial.txt"
    read.print_alignment(config)
    inserts = read.get_inserts(config)
    print(inserts)
    assert len(inserts) == 1
    insert = inserts[0]
    insert.print()
    itd = insert.get_itd(config)
    itd.print()
    itd = itd.prep_for_save(config)
    itd.print()
    itd.reads[0].print()
    assert itd is not None
    assert abs(itd.fix_trailing_length().length - 126) <= 1


##############################
##  RUN 4/5

def test_1610_109_75bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGGTGACCGGCTCGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGGTTCTGCAGCATTTCTTT").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 75
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["600", "601", "602"]


def test_1610_115_24bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGG").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 24
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["601", "602"]


def test_1610_133_66bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAATGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 66
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "604"


def test_1610_15_21bp():
    read = getitd.Read(seq="ACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAGG").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 21
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "596"

def test_1610_15_180bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGCTCCTCAGATAATGAGTACTTCTAC").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert abs(itd.length - 180) <= 1
    assert itd.insertion_site_protein_as == "613"


def test_1610_164_21bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAG").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 21
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "602"


def test_1610_164_99bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGACGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGC").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 99
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in [".", "613"]


def test_1610_17_39bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 39
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "593"


def test_1610_197_39bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 39
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["599","600"]


def test_1610_197_66bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAATGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 66
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in [".", "613"]


def test_1610_209_54bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 54
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in [".", "613"]


def test_1610_21_57bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 57
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in [".", "613"]


def test_1610_224_48bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGGGGAATTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACG").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 48
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "608"


def test_1610_240_75bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTT").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 75
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in [".", "613"]


def test_1610_281_54bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATAGGAGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 54
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["599", "600"]


def test_1610_49_45bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTAC").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 45
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in [".", "613"]


def test_1610_52_54bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 54
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "609"


def test_1610_6_54bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAAGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 54
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["598", "599"]


def test_1610_86_45bp():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCCGACCGGAAAAATGGTCGGTCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTAC").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 45
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "591"


##############################
##  RUN 8

def test_1610_111_39bp_02():
    read = getitd.Read(seq="ACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCAT").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 39
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "596"


def test_1610_111_60bp_02():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCT").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 60
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["613","."]


def test_1610_189_87bp_04():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATCCCACCGGGTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTG").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 87
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as in ["609", "610"]


def test_1610_232_42bp_02():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTGGTCCCTTCCTTAGTGAAGGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 42
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "590"


def test_1610_232_60bp_03():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAGCCACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCT").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    assert insert.length == 60
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert itd.insertion_site_protein_as == "598"


def test_1610_264_198bp_03():
    read = getitd.Read(seq="AACAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAGCCACAGGTGACCGGCTCCTCA").align(config).get_ref_span()
    inserts = read.get_inserts(config)
    assert len(inserts) == 1
    insert = inserts[0]
    itd = insert.get_itd(config)
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert abs(itd.length - 198) <= 1
    assert itd.insertion_site_protein_as in ["614", "615"]

def test_1610_264_198bp_04_nonTrailingThoughShouldBeTrailingITD():
    test_config = dict(config)
    test_config["MAX_TRAILING_BP"] = 1
    read = getitd.Read(seq="GAAATTTAGGTATGAAAGCCAGCTACAGATGGTACAGGTGACCGGCTCCTCAGATAATGAGTACTTCTACGTTGATTTCAGAGAATATGAATATGATCTCAAATGGGAGTTTCCAAGAGAAAATTTAGAGTTTGGTAAGAATGGAATGTGCCAAATGTTTCTGCAGCATTTCTTTTCCATTGGAAAATCTTTAAAATGCACGTACTCACCATTTGTCTTTGCAGGGAAGCCACAGGTGACCGGCTCCTCAG").align(test_config).get_ref_span()
    read.print()
    inserts = read.get_inserts(test_config)
    assert len(inserts) == 1
    insert = inserts[0]
    insert.print()
    itd = insert.get_itd(config)
    itd.print()
    assert itd is not None
    itd = itd.prep_for_save(config)
    itd.set_insertion_site()
    itd.annotate("insertion_site", "protein_as", config)
    assert abs(itd.length - 198) <= 1
    assert itd.insertion_site_protein_as in ["614", "615"]


# Returns a config with the indicated overrides applied.
def hybrid_config(**overrides):
    test_config = dict(config)
    test_config["LIBRARY_TYPE"] = "hybrid"
    test_config.update(overrides)
    return test_config


def test_hybrid_forward_read_starting_within_itd_is_5prime_trailing():
    """
    A forward read that starts inside an ITD has a 5' trailing insert in hybrid mode only.

    Models an ITD duplicating REF[70:140] (70 bp). The read starts 20 bp into the first
    copy, so it contains the last 50 bp of the insert (not in-frame), crosses the
    duplication junction and continues as WT from REF[70]. No read bases are aligned
    5' of the insertion.

    Expected:
    - amplicon: no inserts. Forward amplicon reads start at the primer, so only their
      3' end is checked; the 5' insertion is not trailing and is dropped as not in-frame.
      This is the intended amplicon behavior: such a read would be an artifact.
    - hybrid: one 5' trailing insert whose sequence is exactly the sequenced 50 bp,
      because fragment ends are random and both read ends are checked.
    """
    ref = config["REF"]
    partial = ref[90:140]
    seq = partial + ref[70:270]

    amplicon_read = getitd.Read(seq=seq).align(config).get_ref_span()
    assert amplicon_read.sense == 1
    assert amplicon_read.get_inserts(config) == []

    hybrid_read = getitd.Read(seq=seq).align(hybrid_config()).get_ref_span()
    inserts = hybrid_read.get_inserts(hybrid_config())
    assert len(inserts) == 1
    assert inserts[0].trailing
    assert inserts[0].trailing_end == 5
    assert inserts[0].seq == partial


def test_hybrid_reverse_read_ending_within_itd_is_3prime_trailing():
    """
    A reverse read that ends inside an ITD has a 3' trailing insert in hybrid mode only.

    Mirror image of the forward-read test above. Models an ITD duplicating REF[60:120]
    (60 bp). The read is WT up to REF[120], crosses the duplication junction and ends
    40 bp (not in-frame) into the second copy. No read bases are aligned 3' of the insertion.

    Expected:
    - amplicon: no inserts. Reverse amplicon reads start at the reverse primer, so only
      their 5' end (in reference orientation) is checked; the 3' insertion is not
      trailing and is dropped as not in-frame.
    - hybrid: one 3' trailing insert whose sequence is exactly the sequenced 40 bp.
    """
    ref = config["REF"]
    partial = ref[60:100]
    seq = ref[:120] + partial

    amplicon_read = getitd.Read(seq=seq, sense=-1).align(config).get_ref_span()
    assert amplicon_read.get_inserts(config) == []

    hybrid_read = getitd.Read(seq=seq, sense=-1).align(hybrid_config()).get_ref_span()
    inserts = hybrid_read.get_inserts(hybrid_config())
    assert len(inserts) == 1
    assert inserts[0].trailing
    assert inserts[0].trailing_end == 3
    assert inserts[0].seq == partial


# Same reads as the two tests above: 50 bp sequenced of a 70 bp ITD duplicating REF[70:140]
# (read starts within the ITD), and 40 bp sequenced of a 60 bp ITD duplicating REF[60:120]
# (read ends within the ITD).
READ_STARTING_WITHIN_ITD = config["REF"][90:140] + config["REF"][70:270]
READ_ENDING_WITHIN_ITD = config["REF"][:120] + config["REF"][60:100]


@pytest.mark.parametrize("seq, sense, library_type, trailing_end, sequenced_length, itd_length", [
    (READ_STARTING_WITHIN_ITD, 1, "hybrid", 5, 50, 70),
    (READ_ENDING_WITHIN_ITD, -1, "hybrid", 3, 40, 60),
    (READ_STARTING_WITHIN_ITD, -1, "amplicon", 5, 50, 70),
    (READ_ENDING_WITHIN_ITD, 1, "amplicon", 3, 40, 60),
])
def test_fix_trailing_length_recovers_full_itd_length(
        seq, sense, library_type, trailing_end, sequenced_length, itd_length):
    """
    The full ITD length is recovered from reads that sequence only part of the insert.

    Runs a read through align -> get_inserts -> get_itd -> fix_trailing_length. The
    sequenced part of the insert is shorter than the ITD; fix_trailing_length estimates
    the unsequenced part from the distance (offset) between the insertion point and
    where the sequenced part matches the reference, assuming a tandem duplication:
    5' trailing: length + offset - 1; 3' trailing: offset + 1.

    The hybrid cases cover the read/end combinations that only hybrid mode produces
    (5' trailing on forward reads, 3' trailing on reverse reads); the amplicon cases
    cover the combinations amplicon mode already supported. Same calculation for both.

    Expected: the insert is trailing at the given end with the sequenced length, and
    the recovered length equals the true ITD length (70 or 60 bp).
    """
    test_config = dict(config, LIBRARY_TYPE=library_type)
    read = getitd.Read(seq=seq, sense=sense).align(test_config).get_ref_span()
    inserts = read.get_inserts(test_config)
    assert len(inserts) == 1
    assert inserts[0].trailing_end == trailing_end
    assert inserts[0].length == sequenced_length

    itd = inserts[0].get_itd(test_config)
    assert itd is not None
    assert itd.fix_trailing_length().length == itd_length


def test_hybrid_insert_trailing_at_both_read_ends_is_not_trailing():
    """
    An insert that qualifies as trailing at both read ends is not considered trailing.

    Hand-made alignment: the read consists only of the insertion, with no bases aligned
    to the reference on either side. Hybrid mode checks both ends and both qualify, so
    the insert has no WT anchor in the read and it is unclear which end is truncated.
    In practice such reads fail the alignment score filter; this guards the rule itself.

    Expected: trailing is False and trailing_end is 0, instead of picking the end that
    happens to be checked first.
    """
    read = getitd.Read(seq="GGGGGGGG", sense=1, al_seq="----GGGGGGGG----", al_ref="AAAA--------CCCC")
    insert = getitd.Insert(seq="GGGGGGGG", start=4, end=11, counts=1, reads=[read])
    insert = insert.get_trailing(hybrid_config())
    assert not insert.trailing
    assert insert.trailing_end == 0


def test_hybrid_forward_read_nearly_5prime_trailing_insert_is_extended():
    """
    The MAX_TRAILING_BP fix-up works at the 5' end of a forward read in hybrid mode.

    Hand-made alignment: the read starts with 2 bases ("AA") that match the reference by
    chance, followed by the insertion "TTT" and WT "CCC". With MAX_TRAILING_BP = 2 the
    insert counts as 5' trailing, and the 2 chance-matched bases are moved into it so
    that it actually starts at the read's first base. Only the 5' end qualifies; the 3'
    end has 3 aligned bases.

    Expected: the insert becomes "AATTT" with an unchanged start and end/length grown
    by 2; the read alignment gains 2 gaps on each row so that "AA" is aligned to gaps;
    the alignment score drops by the 2 removed matches.
    """
    read = getitd.Read(seq="AATTTCCC", sense=1, al_score=0, al_seq="--AATTTCCC", al_ref="AAAA---CCC")
    insert = getitd.Insert(seq="TTT", start=4, end=6, counts=1, reads=[read])
    insert = insert.get_trailing(hybrid_config(MAX_TRAILING_BP=2))
    assert insert.trailing
    assert insert.trailing_end == 5
    assert (insert.seq, insert.start, insert.end, insert.length) == ("AATTT", 4, 8, 5)
    assert read.al_seq == "----AATTTCCC"
    assert read.al_ref == "AAAA-----CCC"
    assert read.al_score == -2 * config["COST_MATCH"]


def test_hybrid_set_coverage_uses_all_reads_regardless_of_sense():
    """
    Hybrid mode uses coverage from all reads as the VAF denominator.

    In amplicon mode, an insert supported only by forward reads uses forward-read
    coverage, because only forward reads could have detected it. In hybrid mode, sense
    only reflects which strand aligned better, and reads of either orientation can
    detect the insert, so strand-specific coverage would inflate the VAF.

    Expected: for the same insert supported by a forward read, amplicon mode uses the
    forward-read coverage (25) and hybrid mode the all-reads coverage (40).
    """
    read = getitd.Read(seq="A", sense=1)
    insert = getitd.Insert(seq="AAAAAA", start=10, end=15, counts=1, reads=[read])
    iref_coverage = {"all_reads": {10.5: 40}, "forward_reads": {10.5: 25}, "reverse_reads": {10.5: 15}}
    assert insert.set_coverage(iref_coverage, config).coverage == 25
    assert insert.set_coverage(iref_coverage, hybrid_config()).coverage == 40


def test_filter_inserts_outside_target_exons_14_15():
    """
    Hybrid mode keeps only inserts within FLT3 exons 14-15, including intron 14.

    Hybrid references are padded with intronic (and, at the 5' end, exon 13) sequence.
    Reads running past either end of the reference show up as insertions at its edges
    (start -1 or len(REF) - 1), and other padding insertions are off-target. The small
    annotation has exon13, intron13, exon14 (two labels), intron14, exon15 and intron15,
    so the target window is the first exon14 to the last exon15 base, 0-based (4, 9).

    Expected: inserts whose insertion site touches the window are kept: start 3 (insertion
    right before the first exon 14 base), 4, 6 (intron 14) and 9 (after the last exon 15
    base). Inserts in exon 13 / intron 13 / intron 15 padding and at the reference edges
    (-1, 2, 10, last base) are removed.
    """
    regions = (["exon13"] * 2 + ["intron13"] * 2 + ["exon14", "exon14_JMD"]
               + ["intron14"] * 2 + ["exon15_TKD1"] * 2 + ["intron15"] * 2)
    anno = getitd.pd.DataFrame({"amplicon_bp": range(1, len(regions) + 1), "region": regions})
    first, last = getitd.get_target_window(anno)
    assert (first, last) == (4, 9)

    starts = [-1, 2, 3, 4, 6, 9, 10, len(regions) - 1]
    inserts = [getitd.Insert(seq="AAAAAA", start=start, end=start + 5, counts=1) for start in starts]
    kept = getitd.filter_inserts_outside_target(inserts, {"TARGET_WINDOW": (first, last)})
    assert [insert.start for insert in kept] == [3, 4, 6, 9]


def test_check_annotation_matches_reference():
    """
    The bundled reference (329 bp) and annotation (331 rows: 1 bp per reference base + 2)
    belong together. Any reference of a different length, or an annotation whose amplicon_bp
    is offset or has gaps, is rejected.
    """
    ref = getitd.read_reference("./anno/amplicon.txt").upper()
    anno = getitd.read_annotation("./anno/amplicon_kayser.tsv")
    getitd.check_annotation_matches_reference(anno, ref)

    mismatched = [
        (anno, ref[:-1]),
        (anno, ref + "A"),
        (anno.assign(amplicon_bp=anno["amplicon_bp"] + 1), ref),
        (anno.drop(index=100), ref),
    ]
    for bad_anno, bad_ref in mismatched:
        with pytest.raises(ValueError, match="does not match the reference"):
            getitd.check_annotation_matches_reference(bad_anno, bad_ref)


def parse_cmdline(*args):
    with patch("sys.argv", ["getitd.py", "sample", "R1.fastq", *args]):
        return getitd.parse_config_from_cmdline({})


def library_type_settings(config):
    return (config["REQUIRE_INDEL_FREE_PRIMERS"], config["INFER_SENSE_FROM_ALIGNMENT"], config["MIN_READ_COPIES"])


def test_library_type_defaults_when_options_not_given(capsys):
    """
    Unset primer, sense and read-copy options default per library type:
    amplicon keeps the original defaults silently, hybrid switches all three and
    reports them. No warnings.
    """
    assert library_type_settings(parse_cmdline()) == (True, False, 2)
    assert capsys.readouterr() == ("", "")

    assert library_type_settings(parse_cmdline("-library_type", "hybrid")) == (False, True, 1)
    out, err = capsys.readouterr()
    assert out == ("-library_type hybrid: using -require_indel_free_primers False, "
                   "-infer_sense_from_alignment True, -min_read_copies 1\n")
    assert err == ""


def test_hybrid_warns_but_keeps_conflicting_options(capsys):
    """
    Explicit values are always used. For hybrid, each value that differs from the
    hybrid default is reported; matching values and amplicon overrides are not.
    Only options left unset are listed as filled in, and nothing is listed if all are set.
    """
    config = parse_cmdline("-library_type", "hybrid", "-min_read_copies", "2",
                           "-require_indel_free_primers", "True")
    assert library_type_settings(config) == (True, True, 2)
    out, err = capsys.readouterr()
    assert "-min_read_copies 2 was given" in err
    assert "-require_indel_free_primers True was given" in err
    assert out == "-library_type hybrid: using -infer_sense_from_alignment True\n"

    parse_cmdline("-library_type", "hybrid", "-min_read_copies", "1",
                  "-require_indel_free_primers", "False", "-infer_sense_from_alignment", "True")
    assert capsys.readouterr() == ("", "")

    config = parse_cmdline("-min_read_copies", "1", "-infer_sense_from_alignment", "True")
    assert library_type_settings(config) == (True, True, 1)
    assert capsys.readouterr() == ("", "")
