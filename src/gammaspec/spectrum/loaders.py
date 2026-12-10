from pathlib import Path

import numpy as np

from .spectrum import Spectrum


def load_txt(filename: str | Path) -> Spectrum:
    """Load a text file containing one count value per line."""
    path = Path(filename)
    if path.suffix.lower() != ".txt":
        raise ValueError("expected a .txt file")
    if not path.is_file():
        raise FileNotFoundError(path)

    counts = np.loadtxt(path, dtype=float, ndmin=1)
    return Spectrum(counts=counts, metadata={"source": str(path)})


def load_spe(filename: str | Path) -> Spectrum:
    """Load count data and basic measurement metadata from a MAESTRO .Spe file."""
    path = Path(filename)
    if path.suffix.lower() != ".spe":
        raise ValueError("expected a .Spe file")
    if not path.is_file():
        raise FileNotFoundError(path)

    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    metadata: dict[str, object] = {"source": str(path)}

    def section_line(marker: str) -> int | None:
        for index, line in enumerate(lines):
            if line.strip() == marker:
                return index
        return None

    date_index = section_line("$DATE_MEA:")
    if date_index is not None and date_index + 1 < len(lines):
        metadata["measurement_datetime"] = lines[date_index + 1].strip()

    time_index = section_line("$MEAS_TIM:")
    if time_index is not None and time_index + 1 < len(lines):
        values = lines[time_index + 1].split()
        if len(values) < 2:
            raise ValueError("invalid $MEAS_TIM section in .Spe file")
        live_time, real_time = map(float, values[:2])
        if live_time > real_time:
            raise ValueError("live time cannot be longer than real time")
        metadata["live_time"] = live_time
        metadata["real_time"] = real_time

    data_index = section_line("$DATA:")
    if data_index is None or data_index + 1 >= len(lines):
        raise ValueError("missing $DATA section in .Spe file")

    bounds = lines[data_index + 1].split()
    if len(bounds) < 2:
        raise ValueError("invalid channel bounds in $DATA section")
    first_channel, last_channel = map(int, bounds[:2])
    n_channels = last_channel - first_channel + 1
    if n_channels <= 0:
        raise ValueError("invalid channel bounds in $DATA section")

    first_count_line = data_index + 2
    count_lines = lines[first_count_line : first_count_line + n_channels]
    if len(count_lines) != n_channels:
        raise ValueError(".Spe file ended before all channel counts were read")
    try:
        counts = np.asarray([int(line.strip()) for line in count_lines], dtype=np.int64)
    except ValueError as exc:
        raise ValueError("non-integer count found in $DATA section") from exc

    metadata["first_channel"] = first_channel
    return Spectrum(counts=counts, metadata=metadata)