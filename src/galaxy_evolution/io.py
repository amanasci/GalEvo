import hashlib
import json
import os
from itertools import islice
from pathlib import Path
from tempfile import NamedTemporaryFile

import pyarrow as pa
import pyarrow.parquet as pq


def sha256(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def atomic(path, writer):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, suffix=".part", delete=False) as stream:
        temporary = Path(stream.name)
    try:
        writer(temporary)
        with temporary.open("rb") as stream:
            os.fsync(stream.fileno())
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def write_json(path, data):
    atomic(path, lambda temp: temp.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n"))


def table(path, rows, schema=None):
    batch = pa.Table.from_pylist(rows, schema=schema)
    atomic(path, lambda temp: pq.write_table(batch, temp, compression="zstd"))


def table_batches(path, entries, schema, batch_size=100_000):
    def write(temp):
        with pq.ParquetWriter(temp, schema, compression="zstd") as parquet:
            while batch := list(islice(entries, batch_size)):
                parquet.write_table(pa.Table.from_pylist(batch, schema=schema))

    atomic(path, write)


def rows(path):
    return pq.read_table(path).to_pylist()
