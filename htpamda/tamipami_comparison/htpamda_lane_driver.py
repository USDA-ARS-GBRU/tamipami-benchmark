"""
Run the UNMODIFIED HT-PAMDA pipeline (git `master`) on a chosen subset of lanes.

No HT-PAMDA file is edited. This driver imports the pipeline code and takes every
parameter from HT-PAMDA's own `code/inputs.py` and `code/library_QC_inputs.py`; it overrides
only the names that say WHERE the reads are (FASTQ_DIR, CONTROL_FASTQ_DIR, RUN_NAME and the
control count file). The reads are symlinks to the repository's original FASTQs, selected by lane.

Usage (from <worktree>/code, with the htpamdaenv conda environment):
    python htpamda_lane_driver.py <label> <lanes, e.g. 1,3> <repo_with_fastqs>
Outputs land in <worktree>/output/<label>_*/ (the pipeline's normal output location).
"""
import glob
import os
import sys
import tempfile

label, lanes, fastq_repo = sys.argv[1], sys.argv[2].split(","), os.path.abspath(sys.argv[3])
code_dir = os.getcwd()
sys.path.insert(0, code_dir)
os.chdir("..")  # the pipeline uses paths relative to the repository root, as its own scripts do

import PAMDA  # noqa: E402
import inputs as I  # noqa: E402
import library_QC_inputs as Q  # noqa: E402


def link_lanes(src_dir, dst_dir):
    os.makedirs(dst_dir, exist_ok=True)
    n = 0
    for lane in lanes:
        for f in glob.glob(os.path.join(src_dir, "*_L00%s_R[12]_001.fastq.gz" % lane)):
            os.symlink(f, os.path.join(dst_dir, os.path.basename(f)))
            n += 1
    assert n > 0, "no FASTQs linked from %s" % src_dir
    return n


work = os.path.abspath("lane_inputs/%s" % label)
pamda_dir, ctl_dir = work + "/example_PAMDA_data", work + "/example_PAM_library"
print("linked", link_lanes(os.path.join(fastq_repo, "fastqs/example_PAMDA_data"), pamda_dir),
      "timepoint FASTQs and", link_lanes(os.path.join(fastq_repo, "fastqs/example_PAM_library"), ctl_dir),
      "control FASTQs for lanes", lanes)

# 1. control library QC (produces the control raw counts the main run needs)
ctl_run = "%s_control" % label
PAMDA.library_QC(ctl_run, Q.CONTROL_BARCODE_CSV, ctl_dir, Q.CONTROL_FASTQ, Q.PAM_ORIENTATION,
                 Q.PAM_LENGTH, Q.PAM_START, Q.MAX_PAM_LENGTH, Q.SPACERS,
                 Q.P5_SAMPLE_BARCODE_START, Q.P7_SAMPLE_BARCODE_START)

# 2. main run, every parameter exactly as in inputs.py except the read location
PAMDA.PAMDA_complete(
    "%s_pamda" % label, I.BARCODE_CSV, pamda_dir, I.TIMEPOINT_FASTQ, I.PAM_ORIENTATION,
    I.PAM_LENGTH, I.PAM_START, "output/%s/PAMDA_1_raw_counts.csv.gz" % ctl_run, I.CONTROL_SAMPLE,
    CONTROL_SAMPLE_TIMEPOINT_FASTQ=I.CONTROL_SAMPLE_TIMEPOINT_FASTQ, TIMEPOINTS=I.TIMEPOINTS,
    MAX_PAM_LENGTH=I.MAX_PAM_LENGTH, SPACERS=I.SPACERS,
    P5_SAMPLE_BARCODE_START=I.P5_SAMPLE_BARCODE_START, P7_SAMPLE_BARCODE_START=I.P7_SAMPLE_BARCODE_START,
    USE_TIMEPOINTS=I.USE_TIMEPOINTS, TOP_N_NORMALIZE=I.TOP_N_NORMALIZE, INIT_RATE_EST=I.INIT_RATE_EST,
    READ_SUM_MIN=I.READ_SUM_MIN, TPS_SUM_MIN=I.TPS_SUM_MIN, PAM1_NT_RANK=I.PAM1_NT_RANK,
    PAM2_NT_RANK=I.PAM2_NT_RANK, PAM1_INDEX_RANK=I.PAM1_INDEX_RANK, PAM2_INDEX_RANK=I.PAM2_INDEX_RANK,
    AVERAGE_SPACER=I.AVERAGE_SPACER, HEATMAP_FIXED_MIN=I.HEATMAP_FIXED_MIN,
    HEATMAP_FIXED_MAX=I.HEATMAP_FIXED_MAX, LOG_SCALE_HEATMAP=I.LOG_SCALE_HEATMAP)
print("RATES:", os.path.abspath("output/%s_pamda/PAM_start_%d_length_%d/PAMDA_3_rates.csv"
                               % (label, I.PAM_START, I.PAM_LENGTH)))
