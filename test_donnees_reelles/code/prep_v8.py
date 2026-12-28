"""Check one monthly TraffiDent v8 file and keep the speeds of the stations. usage: prep_v8.py <month.npy> <data dir> <out.npz>
Alignment criterion, no incident used: main lanes and HOV lanes report speeds, ramps and connectors do not."""
import sys
from pathlib import Path
import numpy as np, pandas as pd

src, data, out = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
nodes = np.load(data / "node_order.npy")
kind = pd.read_csv(data / "sensor_meta_feature.csv", sep="\t").drop_duplicates("station_id").set_index("station_id").Type.reindex(nodes).values
a = np.load(src, mmap_mode="r")
N = len(nodes)
transposed = a.shape[0] == N and a.shape[1] != N
T = a.shape[1] if transposed else a.shape[0]
main = np.flatnonzero(kind == "Mainline")
speed = np.empty((T, len(main)), np.float32)
has = np.zeros(N); flow = np.zeros(N); filled = np.zeros(T)
if transposed:
    pos = np.full(N, -1); pos[main] = np.arange(len(main))
    for s in range(0, N, 500):
        x = np.asarray(a[s:s + 500], np.float32)
        v = x[:, :, 2]; ok = v > 0
        has[s:s + 500] = ok.mean(1); flow[s:s + 500] = np.nanmean(x[:, :, 0], 1); filled += ok.sum(0)
        i = np.arange(s, min(s + 500, N)); keep = pos[i] >= 0
        speed[:, pos[i[keep]]] = v[keep].T
else:
    for s in range(0, T, 288):
        x = np.asarray(a[s:s + 288], np.float32)
        v = x[:, :, 2]; ok = v > 0
        has += ok.sum(0) / T; flow += np.nansum(x[:, :, 0], 0) / T; filled[s:s + 288] = ok.sum(1)
        speed[s:s + 288] = v[:, main]
days = filled.reshape(-1, 288).mean(1) / N
g = pd.DataFrame(dict(kind=kind, speed=has > .5, flow=flow)).groupby("kind").agg(speed=("speed", "mean"), flow=("flow", "median")).round(2)
print(Path(src).stem, a.shape, a.dtype, "| days", T // 288, "filled days", int((days > .3).sum()), "| speed share",
      {k: float(g.speed[k]) for k in ("Mainline", "HOV", "On Ramp", "Off Ramp")}, "| median flow", {k: float(g.flow[k]) for k in ("Mainline", "On Ramp")}, flush=True)
np.savez(out, speed=speed, station=nodes[main], days=days)
