"""Write deterministic reference cases with the Python fABBA estimator."""
from pathlib import Path
import sys
import numpy as np
from fABBA import fABBA


def cases():
    rng = np.random.default_rng(2026)
    signals = {
        "pair": [2, 5], "flat": [3] * 9, "line": list(range(10)),
        "zigzag": [0, 1, 0, 2], "wave": np.sin(np.arange(121) / 6),
        "uniform": rng.random(103), "normal": rng.normal(size=144),
        "walk": rng.normal(size=231).cumsum(),
    }
    for name, x in signals.items():
        for sorting in ("lexi", "1-norm", "2-norm"):
            for scl in (0, 0.5, 1, 2):
                for tol, alpha, limit in ((0.01, 0.01, -1), (0.1, 0.5, 5), (0, 0.2, 1)):
                    yield name, x, sorting, scl, tol, alpha, limit


    # Exercise long accepted blocks, a sharp change and a capped final block.
    t = np.arange(1025, dtype=float)
    for name, x in (("ramp", 0.25 * t), ("slow_wave", np.sin(t / 500.0)),
                    ("step", np.where(t < 513, 0.0, 2.0))):
        for limit in (-1, 97):
            yield name, x, "lexi", 1, 0.01, 0.01, limit


def write_reference(path):
    with Path(path).open("w", encoding="ascii") as out:
        def emit(*args):
            print(*args, file=out)
        for name, x, sorting, scl, tol, alpha, limit in cases():
            model = fABBA(tol=tol, alpha=alpha, sorting=sorting, scl=scl,
                          max_len=limit, verbose=0)
            symbols = model.fit_transform(x)
            y = model.inverse_transform(symbols, start=x[0])
            emit(name, sorting, scl, tol, alpha, limit, len(x), len(symbols),
                 len(model.parameters.centers), len(y))
            emit(*x)
            emit(*model.pieces_.ravel())
            emit(*(s.encode("utf-8").hex() for s in symbols))
            emit(*model.parameters.centers.ravel())
            emit(*y)


if __name__ == "__main__":
    write_reference(sys.argv[1])
