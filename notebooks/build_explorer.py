"""Build an offline viewer using the package examples and their tested MATLAB outputs."""
import json
from pathlib import Path
import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def pair(name):
    data = loadmat(ROOT / "data" / "cases" / (name + ".mat"), simplify_cells=True)
    result = loadmat(ROOT / "test" / "fixtures" / ("case_" + name + ".mat"), simplify_cells=True)
    return data, result


def runs(grid):
    flat = grid.ravel()
    cuts = np.r_[0, np.flatnonzero(np.diff(flat)) + 1, flat.size]
    result = []
    for a, b in zip(cuts, cuts[1:]):
        if flat[a]:
            result.extend((int(a), int(b - a), int(flat[a])))
    restored = np.zeros_like(flat)
    for i in range(0, len(result), 3):
        pos, count, label = result[i:i+3]
        restored[pos:pos+count] = label
    assert np.array_equal(restored, flat)
    return result


def surface():
    f, ref = pair("pacific")
    nx, ny, nt = f["mask"].shape
    shape = (nx + 2, ny, nt)
    overlap = np.zeros(shape, dtype=np.int16, order="F")
    direct = np.zeros_like(overlap, order="F")
    for k, tr in enumerate(ref["overlap"], 1):
        for j, day in enumerate(tr["day"]):
            x, y = (np.atleast_1d(tr[key][j]).astype(int) - 1 for key in ("xloc", "yloc"))
            overlap[x, y, day - 1] = k
    for k, tr in enumerate(ref["direct"], 1):
        for ids in tr["idx3"]:
            direct.ravel(order="F")[np.atleast_1d(ids).astype(int) - 1] = k
    panels = []
    for grid in (overlap, direct):
        assert not grid[[0, -1]].any()
        cropped = grid[1:-1]
        assert np.all(f["mask"][cropped > 0])
        panels.append([runs(day) for day in cropped.transpose(2, 1, 0)])
    return dict(start=f["start"], n=nt, nx=nx, ny=ny, panels=panels,
                x=[float(f["lon"][0]-360.25), float(f["lon"][-1]-359.75)],
                y=[float(f["lat"][0]-.25), float(f["lat"][-1]+.25)])


def volume(name):
    f, ref = pair(name)
    dims = f["dims"]
    c = np.unravel_index(f["indices"]-1, dims, order="F")
    llc = name == "llc"
    sides = c[2]+1 if llc else (c[0] < 360).astype(int)
    x = f["lon"] if llc else f["lon"] % 360
    rows = np.column_stack([x, f["lat"], c[-2], ref["predicted"], sides])
    frames = [[[round(float(x), 4), round(float(y), 4), int(z), int(label), int(side)]
               for x, y, z, label, side in rows[c[-1] == t]] for t in range(int(dims[-1]))]
    assert sum(map(len, frames)) == len(f["indices"])
    return dict(start=f["start"], n=len(frames), depth=f["depth"].round(3).tolist(),
                frames=frames, x=[float(x.min()-1), float(x.max()+1)],
                y=[float(f["lat"].min()-1), float(f["lat"].max()+1)])


if __name__ == "__main__":
    cases = dict(pacific=surface(), dateline=volume("dateline"), llc=volume("llc"))
    template = (HERE / "explorer_template.html").read_text()
    text = template.replace("/*DATA*/null", json.dumps(cases, separators=(",", ":")))
    (HERE / "explorer.html").write_text(text)
