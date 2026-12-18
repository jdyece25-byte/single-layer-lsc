"""Figure 9. Ideal PV at all 63 combinations of gain and quantum yield."""
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))

from figure_data import publish
from figure_style import pce_map, plate


def draw(data):
    fig, axes = plate(1, 1, 5.45, bottom=.12, top=.98, right=.90)
    rows = pce_map(axes[0], data)
    caption = (
        "Figure 9. Best PCE (%) for ideal PV at a waveguide thickness of 0.10 cm. "
        "Each cell shows the highest value across 17 SWA and 17 AVT targets for "
        "one combination of geometric gain G and quantum yield Q. "
        f"Of the 63 maxima, {sum(r['stationary'] for r in rows)} met the stationarity criterion."
    )
    return fig, caption, {"heatmap": rows}


if __name__ == "__main__":
    publish(__file__, 9, draw)
