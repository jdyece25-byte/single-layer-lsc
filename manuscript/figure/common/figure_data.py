"""Read target winners, check the complete figure grid and export panels."""
import csv
from dataclasses import asdict, dataclass
from itertools import product
from math import isfinite
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from output import arguments

Q_VALUES = tuple(range(10, 91, 10))  # %
GAINS = (1, 2, 4, 8, 16, 32, 64)
THICKNESSES = (10, 15, 20, 25, 30)  # units of 0.01 cm
SWEEPS = ("SWA", "AVT")
TARGETS = tuple(range(10, 91, 5))
PER_DESIGN = len(SWEEPS) * len(TARGETS)
RS_OHM_M2 = 1.0590689429943045e-4
RSH_OHM_M2 = 1915.5083744666904e-4


@dataclass(frozen=True, order=True)
class Design:
    """Discrete keys keep floating-point roundoff out of joins."""

    mask: int
    gain: int
    q_pct: int
    thickness: int = 10


def sweep_grid(mask, gains=GAINS):
    return {Design(mask, g, q) for g, q in product(gains, Q_VALUES)}


MAP_GAINS = (1, 8, 64)


def required(figure, starts):
    if figure in (5, 6):
        return {Design(0, 8, 90)}
    if figure == 7:
        sizes = {Design(0, 8, q, t) for q, t in product(Q_VALUES, THICKNESSES)}
        return sweep_grid(0) | sizes
    if figure in (8, 9):
        return sweep_grid(0)
    if figure == 10:
        return sweep_grid(7)
    if figure == 11:
        return {Design(mask, g, 90) for g, mask in product(MAP_GAINS, range(8))}
    raise ValueError(figure)


def discrete(x):
    if abs(x - round(x)) > 1e-6:
        raise ValueError(f"Off-grid input {x}")
    return round(x)


@dataclass(frozen=True)
class Row:
    G: int
    t: float
    Q: float
    mask: int
    axis: str
    target: float
    pce: float
    Eg: float
    SWA: float
    AVT: float
    OI: float
    jph: float
    j0: float
    j1sun: float
    stationary: int

    @classmethod
    def parse(cls, record):
        text = {"axis"}
        flags = {"G", "mask", "stationary"}
        args = {}
        for key in cls.__annotations__:
            value = record[key]
            if key not in text:
                value = float(value)
                if not isfinite(value):
                    raise ValueError(f"Nonfinite {key}")
                if key in flags:
                    value = discrete(value)
            args[key] = value
        return cls(**args)

    @property
    def design(self):
        return Design(self.mask, self.G, discrete(100 * self.Q), discrete(100 * self.t))

    @property
    def target_pct(self):
        return discrete(100 * self.target)

    def summary(self):
        return asdict(self)


class Data:
    def __init__(self, number, results):
        self.results = results
        self.starts = 219
        self.pv_mask = 7 if number == 10 else 0
        self.panel_gains = GAINS
        self.cases = {d: {} for d in sorted(required(number, self.starts))}
        source = results or Path(__file__).with_name("targets219.csv")
        if not source.is_file():
            raise FileNotFoundError("Supply --results with a completed 219-start CSV or install targets219.csv")
        with source.open(encoding="utf-8-sig", newline="") as file:
            for record in csv.DictReader(file):
                if int(record["starts"]) != self.starts:
                    raise ValueError("Expected a 219-start calculation")
                record.update(t=record["thickness_cm"], target=float(record["target_pct"]) / 100,
                                  pce=record["best_pce_pct"], stationary=record["best_stationary"])
                row = Row.parse(record)
                if row.design in self.cases:
                    self.add(row)
        if not self.complete:
            raise ValueError(f"Figure {number} needs {self.total} targets, found {self.count} in {source}")

    def add(self, row):
        target = row.axis, row.target_pct
        if row.axis not in SWEEPS or row.target_pct not in TARGETS:
            raise ValueError(f"Unexpected target {target}")
        if abs(getattr(row, row.axis) - row.target) > 1e-7:
            raise ValueError(f"Unmet constraint {row.design}, {target}")
        bucket = self.cases[row.design]
        if target in bucket:
            raise ValueError(f"Duplicate target {row.design}, {target}")
        bucket[target] = row

    @property
    def count(self):
        return sum(map(len, self.cases.values()))

    @property
    def total(self):
        return PER_DESIGN * len(self.cases)

    @property
    def complete(self):
        return self.count == self.total

    def series(self, design, axis):
        bucket = self.cases[design]
        return [bucket[axis, i] for i in TARGETS if (axis, i) in bucket]

    def best(self, design, axis=None):
        rows = self.cases[design]
        if len(rows) != PER_DESIGN:
            return None
        if axis:
            return max(self.series(design, axis), key=lambda row: row.pce)
        # Stable, deterministic tie handling. Both original sweeps remain intact.
        return max((self.best(design, mode) for mode in SWEEPS), key=lambda row: row.pce)

    def rows(self):
        for key, axis in product(self.cases, SWEEPS):
            yield from self.series(key, axis)



def publish(script, number, draw):
    args = arguments(script, sweep=True)
    data = Data(number, args.results)
    fig, caption, tables = draw(data)
    stem = f"Figure{number}"
    for name, table in tables.items():
        with (args.out / f"{stem}-{name}.csv").open("w", encoding="utf-8", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=list(table[0]))
            writer.writeheader()
            writer.writerows(table)
    rows = [row for row in data.rows() if number not in (5, 6) or row.axis == SWEEPS[number-5]]
    stationary = sum(row.stationary for row in rows)
    caption += (f" Each target used {data.starts} starts. Of {len(rows):,} target winners, "
                f"{stationary:,} met the stationarity criterion.")
    (args.out / f"{stem}-caption.txt").write_text(caption + "\n", encoding="utf-8")
    for ext in ("pdf", "svg", "png"):
        fig.savefig(args.out / f"{stem}.{ext}", bbox_inches="tight", pad_inches=.07,
                    dpi=600, facecolor="white")
    plt.close(fig)
    print(f"{stem} verified {data.count} targets with {data.starts} starts each.")
