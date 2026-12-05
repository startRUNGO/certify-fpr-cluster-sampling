# P5a Sudan confirmation (v2): thread caps.  Import this module FIRST, before numpy / scipy / cv2 / torch (every script and test file does).
# SUDAN_THREADS MUST be set in the environment (1..4); there is no default, so a test run and a real run can never differ silently.
#   real runs: run_sudan_vm.sh exports SUDAN_THREADS=4 (prereg section 8 item 3).   tests: every test module sets SUDAN_THREADS = "1" explicitly before this import.
# The values are ASSIGNED (not setdefault), so an inherited environment cannot raise them.
import os
import sys

if "SUDAN_THREADS" not in os.environ:
    sys.exit("sudan_caps: SUDAN_THREADS is not set (1..4).  There is deliberately no default; export it (run_sudan_vm.sh exports 4, the test modules set 1).")
THREADS = int(os.environ["SUDAN_THREADS"])
assert THREADS in (1, 2, 3, 4), ("SUDAN_THREADS must be 1..4", THREADS)
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_k] = str(THREADS)
os.environ["NPROC"] = str(THREADS)
