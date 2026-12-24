#!/usr/bin/env python3
"""Dump Gaia DR4 TAP_SCHEMA table and column metadata (including all nss_* tables) into one Markdown file."""

import argparse
from astroquery.gaia import Gaia

DEFAULT_TABLES = [
    "gaiadr4.gaia_source",
    "gaiadr4.all_source_flags",
    "gaiadr4.all_source_astrometry",
    "gaiadr4.optical_pairs",
]


def fetch_columns(table_names: list[str], include_all_nss: bool = True) -> dict[str, list[dict]]:
    in_clause = ", ".join(f"'{name.replace(chr(39), chr(39)*2)}'" for name in table_names)
    where_clause = f"table_name IN ({in_clause})"
    if include_all_nss:
        where_clause = f"({where_clause}) OR table_name LIKE 'gaiadr4.nss_%'"

    query = (
        "SELECT table_name, column_name, datatype, unit, description "
        "FROM TAP_SCHEMA.columns "
        f"WHERE {where_clause} "
        "ORDER BY table_name, column_name"
    )
    rows = Gaia.launch_job(query).get_results()

    grouped: dict[str, list[dict]] = {name: [] for name in table_names}
    for row in rows:
        tname = str(row["table_name"])
        grouped.setdefault(tname, []).append(
            {
                "name": "" if row["column_name"] is None else str(row["column_name"]),
                "type": "" if row["datatype"] is None else str(row["datatype"]),
                "unit": "" if row["unit"] is None else str(row["unit"]),
                "desc": " ".join(str(row["description"] or "").split()).replace("|", "\\|"),
            }
        )
    return grouped


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Export Gaia DR4 TAP schema slice (including all nss_* tables) to Markdown."
    )
    parser.add_argument(
        "-o", "--output", default="dr4_schema_slice.md", help="Output Markdown path"
    )
    parser.add_argument(
        "--no-nss",
        action="store_true",
        help="Do not automatically include all gaiadr4.nss_* tables",
    )
    parser.add_argument(
        "tables",
        nargs="*",
        default=DEFAULT_TABLES,
        help="Full TAP table names (e.g. gaiadr4.gaia_source)",
    )
    args = parser.parse_args()

    grouped = fetch_columns(args.tables, include_all_nss=not args.no_nss)
    ordered_tables = sorted(grouped.keys())
    lines = ["# Gaia DR4 TAP Schema Slice", ""]

    for table_name in ordered_tables:
        cols = grouped.get(table_name, [])
        lines.append(f"## `{table_name}` ({len(cols)} columns)")
        lines.append("")
        if not cols:
            lines.append("_No columns returned from TAP_SCHEMA.columns (check table name or TAP availability)._")
            lines.append("")
            continue
        lines.append("| Column | Type | Unit | Description |")
        lines.append("| --- | --- | --- | --- |")
        for c in cols:
            lines.append(f"| `{c['name']}` | {c['type']} | {c['unit']} | {c['desc']} |")
        lines.append("")

    with open(args.output, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))

    print(f"Wrote {args.output} ({len(ordered_tables)} tables)")


if __name__ == "__main__":
    main()