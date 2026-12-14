"""Reviewed public case/recording selections, one recording per distinct case."""
from pathlib import Path

VERSION = "1.0.0"
BASE_URL = "https://physionet.org/files/chbmit/1.0.0"
DATASET_URL = "https://physionet.org/content/chbmit/1.0.0/"
# Each selected EDF and at least one annotated event was checked against the
# published per-case summary. No patient names or personal details are used.
CASES = {
    "chb01": "chb01_03.edf",  # seizure 2996–3036 s
    "chb02": "chb02_16.edf",  # 130–212 s
    "chb03": "chb03_01.edf",  # 362–414 s
    "chb05": "chb05_06.edf",  # 417–532 s
    "chb08": "chb08_02.edf",  # 2670–2841 s
    "chb11": "chb11_82.edf",  # 298–320 s
    "chb13": "chb13_40.edf",  # first 142–173 s, second 530–594 s
    "chb14": "chb14_03.edf",  # 1986–2000 s
}
# Constants are project-specific definitions, not diagnostic reference values.
CHANNELS = ("FP1-F7", "FP2-F8")
WINDOW_SECONDS = 10
CONTROLS_PER_CASE = 3
GUARD_SECONDS = 120
BANDS = {"delta": (0.5, 4.0), "theta": (4.0, 8.0),
         "alpha": (8.0, 13.0), "beta": (13.0, 30.0), "gamma": (30.0, 40.0)}
BASE_DIR = Path(__file__).resolve().parent
