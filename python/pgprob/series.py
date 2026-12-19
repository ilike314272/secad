"""Read time series from CSV text: one row per time, columns by name."""
import csv
import io
import math
from dataclasses import dataclass
from datetime import datetime, timezone

import numpy as np

MAX_ROWS = 2_000_000
_FORMATS = ("%m/%d/%Y %H:%M", "%m/%d/%Y %H:%M:%S", "%m/%d/%Y", "%Y-%m-%d %H", "%Y%m%d%H%M", "%m/%d/%y %H:%M")


def _time(text):
    """Seconds since 1970 of a date, as written: local times stay local, so that the hour of the day is right."""
    text = text.strip()
    try:
        t = datetime.fromisoformat(text)
    except ValueError:
        for f in _FORMATS:
            try:
                t = datetime.strptime(text, f)
                break
            except ValueError:
                pass
        else:
            return None
    return t.replace(tzinfo=timezone.utc).timestamp()


def _number(text):
    try:
        v = float(text.strip().replace(",", ""))
        return v if math.isfinite(v) else math.nan
    except ValueError:
        return math.nan


@dataclass
class Table:
    columns: dict       # name -> numbers (NaN where missing) or text
    time: str | None    # column that looks like the time
    dates: set          # columns of dates, held as hours since the midnight before the first one

    def numbers(self):
        return [k for k, v in self.columns.items() if k != self.time and k not in self.dates and v.dtype != object]

    def labels(self):
        return [k for k, v in self.columns.items() if v.dtype == object]

    def column(self, name):
        if name not in self.columns:
            raise ValueError(f"There is no column {name}")
        return self.columns[name]

    def hours(self, name=None):
        """The time in hours. Plain numbers are hours, unless the column is named after days or years."""
        name = name or self.time
        if not name:
            raise ValueError("No time column was found")
        values = self.column(name)
        if values.dtype == object:
            raise ValueError(f"{name} does not hold times")
        if name in self.dates:
            return values
        return values * (24 if name.lower().startswith("day") else 8760 if name.lower().startswith("year") else 1)


def read(text):
    """Text that is not a number becomes NaN; columns without any numbers stay text."""
    text = text.removeprefix("\ufeff")
    delimiter = max(",;\t", key=text[:4096].split("\n", 1)[0].count)
    rows = csv.reader(io.StringIO(text), delimiter=delimiter)
    try:
        head = [h.strip() for h in next(rows, [])]
        if not any(head):
            raise ValueError("The file is empty")
        if all(not math.isnan(_number(h)) for h in head):
            raise ValueError("The first row must hold the column names")
        if len(set(head)) != len(head):
            raise ValueError("Two columns have the same name")
        data = []
        for r in rows:
            if not any(r):
                continue
            if len(data) >= MAX_ROWS:
                raise ValueError(f"The file has more than {MAX_ROWS:,} rows")
            data.append((r + [""] * len(head))[:len(head)])
    except csv.Error as e:
        raise ValueError(f"The file is not CSV: {e}") from None
    if not data:
        raise ValueError("The file has column names but no rows")
    columns, dates = {}, set()
    for name, column in zip(head, zip(*data)):
        values = np.array([_number(v) for v in column])
        if np.isnan(values).mean() > 0.5 and _time(column[0]) is not None:
            seconds = [_time(v) for v in column]
            if None not in seconds:
                seconds = np.array(seconds)
                values = (seconds - seconds.min() // 86400 * 86400) / 3600
                dates.add(name)
        columns[name] = np.array(column, object) if np.isnan(values).all() else values
    words = ("time", "hour", "hours", "day", "days", "year", "years", "t")
    time = next((h for h in head if h in dates), None) or next((h for h in head if columns[h].dtype != object and h.lower().replace("_", " ").split(" ")[0] in words), None)
    return Table(columns, time, dates)
