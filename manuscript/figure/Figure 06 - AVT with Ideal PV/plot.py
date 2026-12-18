"""Figure 6. Ideal PV at fixed AVT."""
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from figure_data import publish
from ideal_sweep import draw

if __name__ == "__main__":
    publish(__file__, 6, lambda data: draw(data, 1))
