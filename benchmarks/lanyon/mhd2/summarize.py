"""Combine the recorded Orszag–Tang checks and generate figures."""

import argparse
import json
from pathlib import Path

import numpy as np

from run import FINAL, GRIDS, HALF_TURN, RHO, averaged_to, initial_state, pressure


def read_results(work):
    result = {"case": "Orszag–Tang periodic ideal MHD", "time": FINAL,
              "timing_ratio_published": False,
              "probes": json.loads((work / "probe.json").read_text())}
    cases = [json.loads((work / f"case-{n}.json").read_text()) for n in GRIDS]
    density_gaps = []
    for before, after in zip(GRIDS, GRIDS[1:]):
        coarse = np.load(work / f"state-{before}.npy", mmap_mode="r", allow_pickle=False)
        fine = np.load(work / f"state-{after}.npy", mmap_mode="r", allow_pickle=False)
        restricted = averaged_to(fine[:, :, RHO:RHO + 1], before)[:, :, 0]
        gap = float(np.mean(np.abs(coarse[:, :, RHO] - restricted)))
        density_gaps.append({"coarse": before, "fine": after, "density_l1": gap})
    density_decreases = all(a["density_l1"] > b["density_l1"]
                            for a, b in zip(density_gaps, density_gaps[1:]))
    result["cases"] = cases
    result["density_restriction"] = density_gaps
    result["gates_pass"] = (density_decreases and all(not c["gate_failures"] for c in cases))
    return result


def compare_reflected(original, reflected):
    n = GRIDS[-1]
    a = np.load(original / f"state-{n}.npy", allow_pickle=False)
    b = np.load(reflected / f"state-{n}.npy", allow_pickle=False)
    initial_a, initial_b = initial_state(n), initial_state(n, reflected=True)
    input_delta = np.abs(initial_a - initial_b)
    output_delta = np.abs(a - b)
    thermal_delta = np.abs(pressure(a) - pressure(b))
    run = json.loads((reflected / f"case-{n}.json").read_text())
    return {
        "direct_initial_half_turn_max": float(np.max(np.abs(initial_a - initial_a[::-1, ::-1] * HALF_TURN))),
        "initial_component_linf_gap": np.max(input_delta, axis=(0, 1)).tolist(),
        "final_component_linf_gap": np.max(output_delta, axis=(0, 1)).tolist(),
        "final_density_l1_gap": float(np.mean(output_delta[:, :, RHO])),
        "final_density_linf_gap": float(np.max(output_delta[:, :, RHO])),
        "final_thermal_pressure_l1_gap": float(np.mean(thermal_delta)),
        "final_thermal_pressure_linf_gap": float(np.max(thermal_delta)),
        "run": run,
    }


def images(work, output, result):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FFMpegWriter

    finest = GRIDS[-1]
    state = np.load(work / f"state-{finest}.npy", allow_pickle=False)
    values = (state[:, :, RHO], pressure(state))
    names = ("Density", "Thermal pressure")
    maps = ("viridis", "magma")

    fig, axes = plt.subplots(1, 2, figsize=(8.0, 4.0), layout="constrained")
    for ax, data, name, cmap in zip(axes, values, names, maps):
        image = ax.imshow(data, origin="lower", extent=(0, 1, 0, 1), cmap=cmap,
                          interpolation="nearest")
        ax.set(title=name, xlabel="x", ylabel="y")
        fig.colorbar(image, ax=ax, shrink=0.78)
    fig.suptitle(f"Orszag–Tang vortex at t={FINAL}, {finest}² cells")
    fig.savefig(output / "orszag-tang-final.png", dpi=170)
    plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(8.0, 5.5), layout="constrained", sharex=True)
    for ax, sl in zip(axes, ("0.3125", "0.4277")):
        for case in result["cases"]:
            n = case["n"]
            ax.plot((np.arange(n) + 0.5) / n, case["pressure_slices"][sl],
                    label=f"{n}²", linewidth=1.0)
        ax.set(title=f"y={sl}", ylabel="Pressure")
    axes[0].legend(loc="best", ncols=4, fontsize="small")
    axes[-1].set_xlabel("x")
    fig.suptitle(f"Orszag–Tang pressure slices at t={FINAL}")
    fig.savefig(output / "orszag-tang-slices.png", dpi=170)
    plt.close(fig)

    with np.load(work / f"frames-{finest}.npz", allow_pickle=False) as archive:
        times, density, thermal = (archive[key] for key in ("times", "density", "pressure"))
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 4.0), layout="constrained")
    plots = []
    for ax, data, name, cmap in zip(axes, (density, thermal), names, maps):
        image = ax.imshow(data[0], origin="lower", extent=(0, 1, 0, 1), cmap=cmap,
                          interpolation="nearest", vmin=float(data.min()), vmax=float(data.max()))
        ax.set(title=name, xlabel="x", ylabel="y")
        fig.colorbar(image, ax=ax, shrink=0.78)
        plots.append(image)
    title = fig.suptitle("")
    writer = FFMpegWriter(fps=8, codec="libx264", extra_args=["-pix_fmt", "yuv420p", "-threads", "2"])
    with writer.saving(fig, str(output / "orszag-tang.mp4"), dpi=130):
        for time, d, p in zip(times, density, thermal):
            title.set_text(f"Orszag–Tang, t={time:.3f}, {finest}² cells averaged to {d.shape[0]}²")
            plots[0].set_data(d)
            plots[1].set_data(p)
            writer.grab_frame()
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--reflected-work", type=Path)
    parser.add_argument("--plots", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    result = read_results(args.work)
    if args.reflected_work is not None:
        result["additional_reflected_input"] = compare_reflected(args.work, args.reflected_work)
    (args.output / "results.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                                              encoding="utf-8")
    if args.plots:
        images(args.work, args.output, result)
    for gap in result["density_restriction"]:
        print(f"{gap['coarse']}² to {gap['fine']}² density L1 {gap['density_l1']:.8g}")
    if not result["gates_pass"]:
        raise SystemExit("An Orszag–Tang accuracy gate failed")


if __name__ == "__main__":
    main()
