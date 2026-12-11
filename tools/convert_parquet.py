"""Build Parquet copies of every XPT dataset in the repository.

For each folder named `xpt`, writes a sibling folder named `parquet` with one
.parquet file per dataset. Values are read from the XPT files, so the Parquet
files hold exactly the same data.

Metadata kept:
- dataset name and label (schema metadata: `dataset_name`, `dataset_label`)
- variable labels (field metadata: `label`)
- the SAS format of date and datetime variables (field metadata: `sas_format`)

Numeric variables with a SAS DATE format become Parquet dates, and DATETIME
variables become timestamps. Missing numeric values become nulls. Character
values are kept as they are in the XPT file (missing character values are
empty strings, as in SAS).

Usage (from the repository root):
    pip install pyreadstat pyarrow
    python tools/convert_parquet.py
"""

import pathlib

import pyarrow as pa
import pyarrow.parquet as pq
import pyreadstat

ROOT = pathlib.Path(__file__).resolve().parents[1]


def convert(xpt_path: pathlib.Path, out_dir: pathlib.Path) -> None:
    df, meta = pyreadstat.read_xport(str(xpt_path))
    table = pa.Table.from_pandas(df, preserve_index=False)

    fields = []
    for field in table.schema:
        md = {}
        label = meta.column_names_to_labels.get(field.name)
        if label:
            md["label"] = label
        fmt = meta.original_variable_types.get(field.name)
        if fmt in ("DATE", "DATETIME"):
            md["sas_format"] = fmt
        typ = field.type
        if fmt == "DATE":
            typ = pa.date32()
        elif fmt == "DATETIME":
            typ = pa.timestamp("s")
        fields.append(pa.field(field.name, typ, metadata=md or None))

    schema = pa.schema(
        fields,
        metadata={
            "dataset_name": meta.table_name or xpt_path.stem.upper(),
            "dataset_label": meta.file_label or "",
            "source": f"{xpt_path.relative_to(ROOT).as_posix()}",
        },
    )
    table = table.cast(schema)
    out_dir.mkdir(exist_ok=True)
    pq.write_table(table, out_dir / f"{xpt_path.stem}.parquet", compression="zstd")


def main() -> None:
    count = 0
    for xpt_dir in sorted(ROOT.glob("**/xpt")):
        if ".git" in xpt_dir.parts or not xpt_dir.is_dir():
            continue
        out_dir = xpt_dir.parent / "parquet"
        for xpt_path in sorted(xpt_dir.glob("*.xpt")):
            convert(xpt_path, out_dir)
            count += 1
    print(f"Wrote {count} Parquet files")


if __name__ == "__main__":
    main()
