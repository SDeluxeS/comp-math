#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt


def read_residual_csv(path: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    with path.open("r", newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            rows.append(
                {
                    "time": float(row["time_tai_seconds_from_J2000"]),
                    "residual": float(row["residual_hz"]),
                    "transmitter": int(row["transmitter_dsn"]),
                    "receiver": int(row["receiver_dsn"]),
                }
            )
    rows.sort(key=lambda item: item["time"])
    return rows


def read_history(result_dir: Path) -> list[dict[str, float]]:
    history_file = result_dir / "orbit_fit_history.csv"
    if not history_file.exists():
        raise FileNotFoundError(f"Не найдена история МНК: {history_file}")

    with history_file.open("r", newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))

    return [
        {
            "iteration": int(row["iteration"]),
            "rms_hz": float(row["rms_hz"]),
            "delta_position_km": float(row["delta_position_km"]),
            "delta_velocity_km_s": float(row["delta_velocity_km_s"]),
        }
        for row in rows
    ]


def read_final_rms(result_dir: Path) -> float:
    final_parameters = result_dir / "orbit_fit_final_parameters.txt"
    for line in final_parameters.read_text(encoding="utf-8").splitlines():
        if line.startswith("final_rms_hz="):
            return float(line.split("=", 1)[1])
    raise ValueError(f"В {final_parameters} отсутствует final_rms_hz")


def make_gap_aware_series(
    data: list[dict[str, Any]], epoch: float
) -> tuple[list[float], list[float]]:
    if not data:
        return [], []

    positive_gaps = [
        data[i]["time"] - data[i - 1]["time"]
        for i in range(1, len(data))
        if data[i]["time"] > data[i - 1]["time"]
    ]
    if positive_gaps:
        ordered_gaps = sorted(positive_gaps)
        median_gap = ordered_gaps[len(ordered_gaps) // 2]
        gap_threshold = max(15.0, 3.0 * median_gap)
    else:
        gap_threshold = 15.0

    x_values: list[float] = []
    y_values: list[float] = []
    previous_time: float | None = None

    for point in data:
        current_time = point["time"]
        if previous_time is not None and current_time - previous_time > gap_threshold:
            x_values.append(math.nan)
            y_values.append(math.nan)
        x_values.append((current_time - epoch) / 3600.0)
        y_values.append(point["residual"])
        previous_time = current_time

    return x_values, y_values


def residual_files(result_dir: Path, history: list[dict[str, float]]) -> list[Path]:
    files = [
        result_dir / f"orbit_fit_iteration_{int(row['iteration']):02d}_residuals.csv"
        for row in history
    ]
    files = [path for path in files if path.exists()]
    final_file = result_dir / "orbit_fit_final_residuals.csv"
    if final_file.exists():
        files.append(final_file)
    return files


def plot_residuals(result_dir: Path, history: list[dict[str, float]]) -> None:
    files = residual_files(result_dir, history)
    if not files:
        raise FileNotFoundError(f"Не найдены файлы невязок в {result_dir}")

    all_rows = [point for path in files for point in read_residual_csv(path)]
    if not all_rows:
        raise ValueError("Файлы невязок пусты")
    epoch = min(point["time"] for point in all_rows)

    columns = 2 if len(files) > 1 else 1
    rows_count = math.ceil(len(files) / columns)
    fig, axes = plt.subplots(
        rows_count,
        columns,
        figsize=(14, 3.5 * rows_count),
        squeeze=False,
    )

    for index, file_path in enumerate(files):
        axis = axes[index // columns][index % columns]
        rows = read_residual_csv(file_path)
        by_station_pair: dict[tuple[int, int], list[dict[str, Any]]] = {}
        for point in rows:
            key = (point["transmitter"], point["receiver"])
            by_station_pair.setdefault(key, []).append(point)

        for pair, pair_rows in sorted(by_station_pair.items()):
            pair_rows.sort(key=lambda point: point["time"])
            x_values, y_values = make_gap_aware_series(pair_rows, epoch)
            axis.plot(
                x_values,
                y_values,
                linewidth=0.8,
                label=f"DSN {pair[0]} → {pair[1]} (n={len(pair_rows)})",
            )

        axis.axhline(0.0, linewidth=0.7)
        if file_path.stem == "orbit_fit_final_residuals":
            title = "Итоговые невязки"
        else:
            iteration = file_path.stem.split("_")[3]
            title = f"Итерация {iteration}"
        axis.set_title(title)
        axis.set_xlabel("Время от первого наблюдения, ч")
        axis.set_ylabel("Невязка OBS − MODEL, Hz")
        axis.grid(True, alpha=0.3)
        if by_station_pair:
            axis.legend(fontsize=7, loc="best")

    for index in range(len(files), rows_count * columns):
        axes[index // columns][index % columns].set_visible(False)

    fig.tight_layout()
    output = result_dir / "orbit_fit_residuals.png"
    fig.savefig(output, dpi=180)
    plt.close(fig)
    print(f"График невязок сохранён: {output}")


def plot_rms_history(
    result_dir: Path, history: list[dict[str, float]], final_rms: float
) -> None:
    if not history:
        raise ValueError("История МНК не содержит итераций")

    x_values = [0] + [int(row["iteration"]) - 1 for row in history[1:]]
    y_values = [row["rms_hz"] for row in history]
    labels = ["Начало"] + [str(int(row["iteration"]) - 1) for row in history[1:]]

    x_values.append(len(history))
    y_values.append(final_rms)
    labels.append("Финал")

    plt.figure(figsize=(8, 4.5))
    plt.plot(x_values, y_values, marker="o")
    plt.xticks(x_values, labels)
    plt.xlabel("Итерация")
    plt.ylabel("RMS невязок, Hz")
    plt.title("Изменение RMS в методе Гаусса — Ньютона")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    output = result_dir / "orbit_fit_rms.png"
    plt.savefig(output, dpi=180)
    plt.close()
    print(f"График RMS сохранён: {output}")


def plot_correction_norms(
    result_dir: Path, history: list[dict[str, float]]
) -> None:
    iterations = [int(row["iteration"]) for row in history]
    position = [row["delta_position_km"] for row in history]
    velocity = [row["delta_velocity_km_s"] for row in history]

    fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    axes[0].plot(iterations, position, marker="o")
    axes[0].set_ylabel("|Δr₀|, km")
    axes[0].set_title("Изменение начального положения")
    axes[0].grid(True, alpha=0.3)

    axes[1].plot(iterations, velocity, marker="o")
    axes[1].set_xlabel("Итерация")
    axes[1].set_ylabel("|Δv₀|, km/s")
    axes[1].set_title("Изменение начальной скорости")
    axes[1].grid(True, alpha=0.3)

    fig.tight_layout()
    output = result_dir / "orbit_fit_corrections.png"
    fig.savefig(output, dpi=180)
    plt.close(fig)
    print(f"График поправок сохранён: {output}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", type=Path, default=Path("results"))
    args = parser.parse_args()

    history = read_history(args.results)
    final_rms = read_final_rms(args.results)
    plot_residuals(args.results, history)
    plot_rms_history(args.results, history, final_rms)
    plot_correction_norms(args.results, history)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
