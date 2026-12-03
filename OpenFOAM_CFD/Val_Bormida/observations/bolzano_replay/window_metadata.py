"""Reconcile the time supports of the two BTEX observation editions."""
from datetime import datetime


def _index(rows, fields):
    site, start, end, device, measured = fields
    exact = {}
    minute_to_exact = {}
    for row in rows:
        if not row[start]:
            continue
        lo, hi = datetime.fromisoformat(row[start]), datetime.fromisoformat(row[end])
        key = (row[site], lo, hi, row[device])
        minute = (row[site], lo.isoformat(timespec="minutes"), hi.isoformat(timespec="minutes"), row[device])
        if key in exact or minute in minute_to_exact:
            raise ValueError(f"Ambiguous sample when comparing at minute precision: {minute}")
        measured_text = row[measured].strip()
        exact[key] = float(measured_text) if measured_text else None
        minute_to_exact[minute] = key
    return exact, minute_to_exact


def compare_samples(tabulated, original):
    """Keep the original minute-key results and separately evaluate precise support."""
    tab, tab_minute = _index(tabulated, ("Sample ID", "Date/Time (sampling start)", "Date/Time (sampling end)",
                                       "Method comm (VB: vacuum-filled glass bottl...)", "SF6 [pptv]"))
    orig, orig_minute = _index(original, ("ID", "SamplingStart", "SamplingEnd", "Method", "SF6 [ppt]"))
    common_minutes = sorted(tab_minute.keys() & orig_minute.keys())
    common_exact = tab.keys() & orig.keys()
    timing_differences, mismatched_values = [], []
    for key in common_minutes:
        a, b = tab_minute[key], orig_minute[key]
        if a != b:
            timing_differences.append({
                "minute_key": list(key),
                "tabular_interval": [a[i].isoformat() for i in (1, 2)],
                "original_interval": [b[i].isoformat() for i in (1, 2)],
                "original_minus_tabular_start_s": (b[1] - a[1]).total_seconds(),
                "original_minus_tabular_end_s": (b[2] - a[2]).total_seconds(),
                "same_reported_value": tab[a] == orig[b],
            })
        if tab[a] != orig[b]:
            mismatched_values.append({"key": list(key), "tabular_pptv": tab[a], "original_pptv": orig[b]})
    return {
        "tabular_count": len(tab), "original_count": len(orig),
        # Historical backwards-compatible fields are explicitly keyed at minute precision.
        "common_key_count": len(common_minutes), "key_precision": "minute",
        "only_original": [list(k) for k in sorted(orig_minute.keys() - tab_minute.keys())],
        "only_tabular": [list(k) for k in sorted(tab_minute.keys() - orig_minute.keys())],
        "mismatched_values": mismatched_values,
        "exact_support": {
            "common_key_count": len(common_exact),
            "only_original_count": len(orig.keys() - common_exact),
            "only_tabular_count": len(tab.keys() - common_exact),
            "mismatched_values_count": sum(tab[k] != orig[k] for k in common_exact),
        },
        "timing_differences_at_shared_minute_keys": timing_differences,
    }
