"""Reviewed public case/recording selections, one recording per distinct case."""
from pathlib import Path

VERSION = "1.0.0"
BASE_URL = "https://physionet.org/files/chbmit/1.0.0"
DATASET_URL = "https://physionet.org/content/chbmit/1.0.0/"
CASES = {
    "chb01": "chb01_03.edf",
    "chb02": "chb02_16.edf",
    "chb03": "chb03_01.edf",
    "chb05": "chb05_06.edf",
    "chb08": "chb08_02.edf",
    "chb11": "chb11_82.edf",
    "chb13": "chb13_40.edf",
    "chb14": "chb14_03.edf",
}
CHANNELS = ("FP1-F7", "FP2-F8")
WINDOW_SECONDS = 10
CONTROLS_PER_CASE = 3
GUARD_SECONDS = 120
BANDS = {"delta": (0.5, 4.0), "theta": (4.0, 8.0),
         "alpha": (8.0, 13.0), "beta": (13.0, 30.0), "gamma": (30.0, 40.0)}
BASE_DIR = Path(__file__).resolve().parent
