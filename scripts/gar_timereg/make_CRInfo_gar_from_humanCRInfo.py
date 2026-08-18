#!/usr/bin/env python3

"""Build a GAR CRInfo MAT file by translating the human PECA prior.

The original PECA repository ships `CRInfo_human.mat` and `CRInfo_mouse.mat`
as precomputed assets, but this repo does not include the source script that
created them. This helper reconstructs the GAR equivalent expected by
`PECA_network_gar.m` by orthology/name transfer from the human file.

What is transferred:
  - `CR_TF`: binary chromatin-regulator x TF incidence matrix
  - `C_TFName`: GAR TF names aligned to the transferred columns
  - `CRName`: best-effort GAR labels for the CR rows

What is recomputed for GAR:
  - `TFS`: per-TF scaling vector used in the PECA CR formula, optionally
    recomputed from the GAR TPM matrix when the GAR TF is present there

Transfer strategy:
  - GAR TFs are matched to human TF symbols using the same exact-first,
    final-a/b-removal fallback already used elsewhere in this repo.
  - If one human TF maps to multiple GAR paralogs, the human column is
    duplicated so each GAR TF retains the same CR prior.
  - CR names are relabeled to GAR genes when there is a unique, obvious
    name match in the GAR expression gene universe; otherwise the original
    human CR symbol is kept as the label.
"""

from __future__ import annotations

import argparse
import csv
import math
import struct
import sys
import time
import zlib
from collections import defaultdict
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]

import numpy as np

scipy_loadmat = None
scipy_savemat = None

try:
    from scipy.io import loadmat as scipy_loadmat
    from scipy.io import savemat as scipy_savemat
except Exception:
    scipy_loadmat = None
    scipy_savemat = None


MI_INT8 = 1
MI_UINT8 = 2
MI_INT16 = 3
MI_UINT16 = 4
MI_INT32 = 5
MI_UINT32 = 6
MI_SINGLE = 7
MI_DOUBLE = 9
MI_INT64 = 12
MI_UINT64 = 13
MI_MATRIX = 14
MI_COMPRESSED = 15
MI_UTF8 = 16
MI_UTF16 = 17
MI_UTF32 = 18

MX_CELL_CLASS = 1
MX_CHAR_CLASS = 4
MX_DOUBLE_CLASS = 6
MX_UINT8_CLASS = 9

MI_TYPE_TO_STRUCT = {
    MI_INT8: "b",
    MI_UINT8: "B",
    MI_INT16: "h",
    MI_UINT16: "H",
    MI_INT32: "i",
    MI_UINT32: "I",
    MI_SINGLE: "f",
    MI_DOUBLE: "d",
    MI_INT64: "q",
    MI_UINT64: "Q",
}

MI_TYPE_TO_SIZE = {
    MI_INT8: 1,
    MI_UINT8: 1,
    MI_INT16: 2,
    MI_UINT16: 2,
    MI_INT32: 4,
    MI_UINT32: 4,
    MI_SINGLE: 4,
    MI_DOUBLE: 8,
    MI_INT64: 8,
    MI_UINT64: 8,
}


def clean_name(value: str) -> str:
    return value.strip().lower()


def remove_final_ab_for_matching(value: str) -> str:
    value = clean_name(value)
    if len(value) > 1 and value[-1] in {"a", "b"}:
        return value[:-1]
    return value


def read_nonempty_lines(path: Path) -> list[str]:
    items: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            items.append(line.split()[0])
    return items


def write_name_list(path: Path, values: list[str]) -> None:
    with path.open("w") as handle:
        for value in values:
            handle.write(f"{value}\n")


def canonicalize_output_name(value: str) -> str:
    return clean_name(value)


def read_gar_gene_universe(path: Path) -> set[str]:
    genes: set[str] = set()
    with path.open() as handle:
        reader = csv.reader(handle)
        first = True
        for row in reader:
            if not row:
                continue
            gene = clean_name(row[0])
            if first and gene == "gene_id":
                first = False
                continue
            first = False
            if gene:
                genes.add(gene)
    return genes


def read_gar_tpm_matrix(path: Path) -> dict[str, list[float]]:
    rows: dict[str, list[float]] = {}
    with path.open() as handle:
        reader = csv.reader(handle)
        for row in reader:
            if not row:
                continue
            gene = clean_name(row[0])
            if not gene:
                continue
            try:
                values = [float(value) for value in row[1:] if value != ""]
            except ValueError:
                continue
            if not values:
                continue
            rows[gene] = values
    return rows


def clean_optional_name(value: str | None) -> str:
    if value is None:
        return ""
    value = str(value).strip()
    if not value or value.upper() == "NA":
        return ""
    return clean_name(value)


def compute_tfs_from_values(values: list[float]) -> float:
    max_tf = max(values)
    min_tf = min(values)
    if max_tf <= 0:
        return 0.0
    return math.sqrt(max_tf * (max_tf / (min_tf + 0.5)))


def read_orthology_human_to_gar_map(
    path: Path,
    gar_col: str,
    human_col: str,
    allowed_gar_names: set[str] | None = None,
) -> tuple[dict[str, list[str]], list[dict[str, str]]]:
    human_to_gar: dict[str, list[str]] = defaultdict(list)
    diagnostics: list[dict[str, str]] = []

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        missing = [col for col in (gar_col, human_col) if col not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(
                f"Orthology CSV {path} is missing required column(s): {', '.join(missing)}"
            )

        seen_pairs: set[tuple[str, str]] = set()
        for row in reader:
            gar_name = clean_optional_name(row.get(gar_col))
            human_name = clean_optional_name(row.get(human_col))

            if not gar_name or not human_name:
                continue
            if allowed_gar_names is not None and gar_name not in allowed_gar_names:
                continue

            pair = (human_name, gar_name)
            if pair in seen_pairs:
                continue
            seen_pairs.add(pair)

            human_to_gar[human_name].append(gar_name)
            diagnostics.append(
                {
                    "source_human_gene": human_name,
                    "gar_gene_name": gar_name,
                    "source_type": "orthology_csv",
                }
            )

    return human_to_gar, diagnostics


def build_gar_to_human_tf_map(
    human_tf_file: Path,
    gar_tf_file: Path,
) -> tuple[dict[str, list[str]], list[dict[str, str]]]:
    human_tf = {clean_name(x) for x in read_nonempty_lines(human_tf_file)}
    gar_tf = read_nonempty_lines(gar_tf_file)

    human_to_gar: dict[str, list[str]] = defaultdict(list)
    diagnostics: list[dict[str, str]] = []

    for gar_tf_name in gar_tf:
        gar_lower = clean_name(gar_tf_name)
        ab_removed = remove_final_ab_for_matching(gar_lower)

        matched_human_tf = ""
        match_type = ""

        if gar_lower in human_tf:
            matched_human_tf = gar_lower
            match_type = "exact_lowercase_match"
        elif ab_removed in human_tf and ab_removed != gar_lower:
            matched_human_tf = ab_removed
            match_type = "a_or_b_removed_for_matching_only"

        if not matched_human_tf:
            continue

        human_to_gar[matched_human_tf].append(gar_tf_name)
        diagnostics.append(
            {
                "gar_tf_name": gar_tf_name,
                "gar_lower": gar_lower,
                "gar_ab_removed_for_match": ab_removed,
                "matched_human_tf": matched_human_tf,
                "match_type": match_type,
            }
        )

    return human_to_gar, diagnostics


def map_cr_name_to_gar(
    human_cr_name: str,
    gar_gene_universe: set[str],
) -> tuple[str, str]:
    human_lower = clean_name(human_cr_name)

    if human_lower in gar_gene_universe:
        return human_lower, "exact_lowercase_match"

    a_hit = f"{human_lower}a" if f"{human_lower}a" in gar_gene_universe else ""
    b_hit = f"{human_lower}b" if f"{human_lower}b" in gar_gene_universe else ""

    if a_hit and not b_hit:
        return a_hit, "append_a_match"
    if b_hit and not a_hit:
        return b_hit, "append_b_match"
    if a_hit and b_hit:
        return human_cr_name, "ambiguous_a_b_kept_human_name"

    return human_cr_name, "no_gar_match_kept_human_name"


def map_cr_name_to_gar_by_orthology(
    human_cr_name: str,
    human_to_gar: dict[str, list[str]],
) -> tuple[str, str]:
    human_lower = clean_name(human_cr_name)
    gar_matches = human_to_gar.get(human_lower, [])

    if not gar_matches:
        return human_cr_name, "no_orthology_match_kept_human_name"
    if len(gar_matches) == 1:
        return gar_matches[0], "orthology_unique_match"
    return human_cr_name, "orthology_multiple_kept_human_name"


def as_column_cell(values: list[str]) -> np.ndarray:
    arr = np.empty((len(values), 1), dtype=object)
    for idx, value in enumerate(values):
        arr[idx, 0] = value
    return arr


def _pad8(data: bytes) -> bytes:
    return data + (b"\x00" * ((8 - (len(data) % 8)) % 8))


def _pack_element(mi_type: int, payload: bytes) -> bytes:
    return struct.pack("<II", mi_type, len(payload)) + payload + (b"\x00" * ((8 - (len(payload) % 8)) % 8))


def _char_matrix_payload(name: str, value: str) -> bytes:
    char_bytes = value.encode("latin1")
    payload = bytearray()
    payload += _pack_element(MI_UINT32, struct.pack("<II", MX_CHAR_CLASS, 0))
    payload += _pack_element(MI_INT32, struct.pack("<ii", 1, len(value)))
    payload += _pack_element(MI_INT8, name.encode("utf-8"))
    payload += _pack_element(MI_UINT8, char_bytes)
    return bytes(payload)


def _cellstr_matrix_payload(name: str, values: list[str]) -> bytes:
    payload = bytearray()
    payload += _pack_element(MI_UINT32, struct.pack("<II", MX_CELL_CLASS, 0))
    payload += _pack_element(MI_INT32, struct.pack("<ii", len(values), 1))
    payload += _pack_element(MI_INT8, name.encode("utf-8"))
    for value in values:
        payload += _pack_element(MI_MATRIX, _char_matrix_payload("", value))
    return bytes(payload)


def _numeric_matrix_payload(name: str, array: np.ndarray) -> bytes:
    if array.dtype == np.uint8:
        mx_class = MX_UINT8_CLASS
        mi_type = MI_UINT8
    else:
        array = np.asarray(array, dtype=np.float64)
        mx_class = MX_DOUBLE_CLASS
        mi_type = MI_DOUBLE

    payload = bytearray()
    payload += _pack_element(MI_UINT32, struct.pack("<II", mx_class, 0))
    payload += _pack_element(MI_INT32, struct.pack("<" + "i" * array.ndim, *array.shape))
    payload += _pack_element(MI_INT8, name.encode("utf-8"))
    payload += _pack_element(mi_type, np.asfortranarray(array).tobytes(order="F"))
    return bytes(payload)


def fallback_savemat(path: Path, data: dict[str, np.ndarray | list[str]]) -> None:
    header_text = f"MATLAB 5.0 MAT-file, Platform: GLNXA64, Created on: {time.ctime()}"
    header = header_text.encode("ascii", errors="replace")[:116].ljust(116, b" ")
    header += b"\x00" * 8
    header += struct.pack("<H2s", 0x0100, b"IM")

    payload = bytearray(header)
    for name, value in data.items():
        if isinstance(value, np.ndarray) and value.dtype == object:
            matrix_payload = _cellstr_matrix_payload(name, [str(x[0]) for x in value])
        elif isinstance(value, np.ndarray):
            matrix_payload = _numeric_matrix_payload(name, value)
        else:
            raise TypeError(f"Unsupported MAT value type for {name}: {type(value)!r}")
        payload += _pack_element(MI_MATRIX, matrix_payload)

    path.write_bytes(bytes(payload))


class MatReader:
    def __init__(self, data: bytes):
        self.data = data
        self.pos = 0
        self.length = len(data)

    def read_tag(self) -> tuple[int, int, bytes] | None:
        if self.pos + 4 > self.length:
            return None
        first = struct.unpack_from("<I", self.data, self.pos)[0]
        small_type = first & 0xFFFF
        small_bytes = first >> 16
        if small_bytes and small_type in {
            MI_INT8,
            MI_UINT8,
            MI_INT16,
            MI_UINT16,
            MI_INT32,
            MI_UINT32,
            MI_SINGLE,
            MI_DOUBLE,
            MI_INT64,
            MI_UINT64,
            MI_MATRIX,
            MI_COMPRESSED,
            MI_UTF8,
            MI_UTF16,
            MI_UTF32,
        } and small_bytes <= 4:
            payload = self.data[self.pos + 4 : self.pos + 8][:small_bytes]
            self.pos += 8
            return small_type, small_bytes, payload
        if self.pos + 8 > self.length:
            return None
        mi_type, num_bytes = struct.unpack_from("<II", self.data, self.pos)
        start = self.pos + 8
        end = start + num_bytes
        payload = self.data[start:end]
        self.pos = end + ((8 - (num_bytes % 8)) % 8)
        return mi_type, num_bytes, payload


def _parse_numeric(mi_type: int, payload: bytes) -> np.ndarray:
    fmt = MI_TYPE_TO_STRUCT[mi_type]
    size = MI_TYPE_TO_SIZE[mi_type]
    count = len(payload) // size
    values = struct.unpack("<" + fmt * count, payload[: count * size])
    if mi_type == MI_UINT8:
        return np.asarray(values, dtype=np.uint8)
    return np.asarray(values, dtype=np.float64)


def _parse_matrix_payload(payload: bytes) -> tuple[str, np.ndarray]:
    reader = MatReader(payload)
    _, _, flags_payload = reader.read_tag()
    mx_class = struct.unpack_from("<I", flags_payload, 0)[0] & 0xFF
    dims_type, _, dims_payload = reader.read_tag()
    dims = tuple(int(x) for x in _parse_numeric(dims_type, dims_payload))
    _, _, name_payload = reader.read_tag()
    name = name_payload.decode("utf-8", errors="ignore")

    if mx_class == MX_CELL_CLASS:
        values = np.empty(dims, dtype=object)
        total = int(np.prod(dims))
        flat: list[str] = []
        for _ in range(total):
            _, _, cell_payload = reader.read_tag()
            _, cell_value = _parse_matrix_payload(cell_payload)
            flat.append(str(cell_value))
        values.reshape(-1, order="F")[:] = flat
        return name, values

    data_type, _, data_payload = reader.read_tag()
    if mx_class == MX_CHAR_CLASS:
        if data_type == MI_UINT8:
            value = data_payload.decode("latin1", errors="ignore").rstrip("\x00")
        elif data_type == MI_UINT16:
            codepoints = struct.unpack("<" + "H" * (len(data_payload) // 2), data_payload)
            value = "".join(chr(x) for x in codepoints).rstrip("\x00")
        else:
            value = data_payload.decode("latin1", errors="ignore").rstrip("\x00")
        return name, np.asarray(value)

    values = _parse_numeric(data_type, data_payload)
    reshaped = values.reshape(dims, order="F")
    if mx_class == MX_UINT8_CLASS:
        reshaped = reshaped.astype(np.uint8, copy=False)
    return name, reshaped


def _parse_mat_elements(data: bytes) -> list[tuple[str, np.ndarray]]:
    reader = MatReader(data)
    items: list[tuple[str, np.ndarray]] = []
    while reader.pos < reader.length:
        tag = reader.read_tag()
        if tag is None:
            break
        mi_type, _, payload = tag
        if mi_type == MI_COMPRESSED:
            items.extend(_parse_mat_elements(zlib.decompress(payload)))
        elif mi_type == MI_MATRIX:
            items.append(_parse_matrix_payload(payload))
        else:
            raise ValueError(f"Unsupported MAT element type {mi_type}")
    return items


def fallback_loadmat(path: Path) -> dict[str, np.ndarray]:
    raw = path.read_bytes()
    pos = 128
    items: list[tuple[str, np.ndarray]] = []
    while pos + 8 <= len(raw):
        mi_type, num_bytes = struct.unpack_from("<II", raw, pos)
        start = pos + 8
        end = start + num_bytes
        payload = raw[start:end]
        if mi_type == MI_COMPRESSED:
            items.extend(_parse_mat_elements(zlib.decompress(payload)))
        elif mi_type == MI_MATRIX:
            items.append(_parse_matrix_payload(payload))
        else:
            raise ValueError(f"Unsupported top-level MAT element type {mi_type} in {path}")

        next_pos = end
        if next_pos + 8 <= len(raw):
            next_type = struct.unpack_from("<I", raw, next_pos)[0]
            if next_type not in {MI_MATRIX, MI_COMPRESSED}:
                next_pos = end + ((8 - (num_bytes % 8)) % 8)
        pos = next_pos
    return {name: value for name, value in items}


def loadmat_compat(path: Path) -> dict[str, np.ndarray]:
    if scipy_loadmat is not None:
        return scipy_loadmat(path, squeeze_me=True, struct_as_record=False)
    return fallback_loadmat(path)


def savemat_compat(path: Path, data: dict[str, np.ndarray]) -> None:
    if scipy_savemat is not None:
        scipy_savemat(path, data, format="5", do_compression=False)
        return
    fallback_savemat(path, data)


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def flatten_matlab_strings(value: np.ndarray) -> list[str]:
    flat = np.asarray(value, dtype=object).reshape(-1, order="F")
    return [str(item) for item in flat]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--human-crinfo",
        default=str(PROJECT_ROOT / "GAR_TimeReg/PECA-master/Data/CRInfo_human.mat"),
    )
    parser.add_argument(
        "--human-tf",
        default=str(PROJECT_ROOT / "GAR_TimeReg/PECA-master/Data/TFName_human.txt"),
    )
    parser.add_argument(
        "--gar-tf",
        default=str(PROJECT_ROOT / "GAR_TimeReg/PECA-master/Data/TFName_gar.txt"),
    )
    parser.add_argument(
        "--gar-gene-universe",
        default=str(PROJECT_ROOT / "GAR_TimeReg/input/filtered_TPM.csv"),
    )
    parser.add_argument(
        "--out-crinfo",
        default=str(PROJECT_ROOT / "GAR_TimeReg/PECA-master/Data/CRInfo_gar.mat"),
    )
    parser.add_argument(
        "--out-tf-map",
        default=str(PROJECT_ROOT / "GAR_TimeReg/PECA-master/Data/CRInfo_gar.tf_map.tsv"),
    )
    parser.add_argument(
        "--out-cr-map",
        default=str(PROJECT_ROOT / "GAR_TimeReg/PECA-master/Data/CRInfo_gar.cr_map.tsv"),
    )
    parser.add_argument(
        "--out-tfs-compare",
        default=str(PROJECT_ROOT / "GAR_TimeReg/PECA-master/Data/CRInfo_gar.tfs_compare.tsv"),
    )
    parser.add_argument(
        "--out-ctfname-list",
        default=str(PROJECT_ROOT / "GAR_TimeReg/PECA-master/Data/CRInfo_gar.C_TFName.txt"),
    )
    parser.add_argument(
        "--out-crname-list",
        default=str(PROJECT_ROOT / "GAR_TimeReg/PECA-master/Data/CRInfo_gar.CRName.txt"),
    )
    parser.add_argument(
        "--orthology-csv",
        default="",
        help=(
            "Optional EggNOG/orthology CSV with GAR-side genes and mapped human genes. "
            "When provided, TF and CR conservation will be gated by this file."
        ),
    )
    parser.add_argument(
        "--orthology-gar-col",
        default="vst_gene",
        help="GAR gene column in --orthology-csv.",
    )
    parser.add_argument(
        "--orthology-human-col",
        default="final_mapped_gene",
        help="Human mapped-gene column in --orthology-csv.",
    )
    parser.add_argument(
        "--tfs-source",
        choices=("gar_tpm", "human"),
        default="gar_tpm",
        help=(
            "How to populate the output TFS vector: recompute from GAR TPM values "
            "or copy the original human TFS value for each retained/mapped TF column."
        ),
    )
    parser.add_argument(
        "--keep-unmatched-cr",
        action="store_true",
        help="Keep CR rows whose names cannot be mapped into the GAR gene universe.",
    )
    args = parser.parse_args()

    human_crinfo = Path(args.human_crinfo)
    human_tf = Path(args.human_tf)
    gar_tf = Path(args.gar_tf)
    gar_gene_universe = Path(args.gar_gene_universe)
    orthology_csv = Path(args.orthology_csv) if args.orthology_csv else None
    out_crinfo = Path(args.out_crinfo)
    out_tf_map = Path(args.out_tf_map)
    out_cr_map = Path(args.out_cr_map)
    out_tfs_compare = Path(args.out_tfs_compare)
    out_ctfname_list = Path(args.out_ctfname_list)
    out_crname_list = Path(args.out_crname_list)

    out_crinfo.parent.mkdir(parents=True, exist_ok=True)

    mat = loadmat_compat(human_crinfo)
    human_ctf = flatten_matlab_strings(mat["C_TFName"])
    human_cr = flatten_matlab_strings(mat["CRName"])
    human_cr_tf = np.asarray(mat["CR_TF"], dtype=np.uint8)
    human_tfs = np.asarray(mat["TFS"], dtype=float).reshape(-1)

    if human_cr_tf.shape != (len(human_cr), len(human_ctf)):
        raise ValueError(
            "Unexpected CRInfo_human.mat shape mismatch: "
            f"CR_TF={human_cr_tf.shape}, CRs={len(human_cr)}, TFs={len(human_ctf)}"
        )

    gar_tf_names = read_nonempty_lines(gar_tf)
    gar_tf_name_set = {clean_name(x) for x in gar_tf_names}

    if orthology_csv is not None:
        human_to_gar, gar_tf_diagnostics = read_orthology_human_to_gar_map(
            orthology_csv,
            args.orthology_gar_col,
            args.orthology_human_col,
            allowed_gar_names=gar_tf_name_set,
        )
        orthology_human_to_gar_all, orthology_cr_diagnostics = read_orthology_human_to_gar_map(
            orthology_csv,
            args.orthology_gar_col,
            args.orthology_human_col,
            allowed_gar_names=None,
        )
    else:
        human_to_gar, gar_tf_diagnostics = build_gar_to_human_tf_map(human_tf, gar_tf)
        orthology_human_to_gar_all = {}
        orthology_cr_diagnostics = []

    gar_gene_set = read_gar_gene_universe(gar_gene_universe)
    gar_tpm = read_gar_tpm_matrix(gar_gene_universe)

    out_ctf: list[str] = []
    out_tfs: list[float] = []
    out_cr_tf_columns: list[np.ndarray] = []
    tf_rows: list[dict[str, object]] = []
    tfs_rows: list[dict[str, object]] = []
    gar_tfs_count = 0
    human_fallback_count = 0

    for human_idx, human_tf_name in enumerate(human_ctf):
        gar_matches = human_to_gar.get(clean_name(human_tf_name), [])
        if not gar_matches:
            continue

        for gar_tf_name in gar_matches:
            gar_tf_lower = clean_name(gar_tf_name)
            human_tfs_value = float(human_tfs[human_idx])
            if args.tfs_source == "human":
                gar_tfs_value = ""
                final_tfs_value = human_tfs_value
                tfs_source = "human_original"
                human_fallback_count += 1
            elif gar_tf_lower in gar_tpm:
                gar_tfs_value = compute_tfs_from_values(gar_tpm[gar_tf_lower])
                final_tfs_value = gar_tfs_value
                tfs_source = "gar_tpm"
                gar_tfs_count += 1
            else:
                gar_tfs_value = ""
                final_tfs_value = human_tfs_value
                tfs_source = "human_fallback_missing_gar_tpm"
                human_fallback_count += 1

            out_ctf.append(canonicalize_output_name(gar_tf_name))
            out_tfs.append(final_tfs_value)
            out_cr_tf_columns.append(human_cr_tf[:, human_idx])
            tf_rows.append(
                {
                    "source_human_tf": human_tf_name,
                    "gar_tf_name": gar_tf_name,
                    "source_column_index_1based": human_idx + 1,
                    "tfs_value": final_tfs_value,
                }
            )
            tfs_rows.append(
                {
                    "source_human_tf": human_tf_name,
                    "gar_tf_name": gar_tf_name,
                    "source_column_index_1based": human_idx + 1,
                    "human_tfs_value": human_tfs_value,
                    "gar_tfs_value": gar_tfs_value,
                    "final_tfs_value": final_tfs_value,
                    "tfs_source": tfs_source,
                    "abs_delta_final_vs_human": abs(final_tfs_value - human_tfs_value),
                }
            )

    if not out_ctf:
        raise ValueError("No human CRInfo TF columns mapped onto GAR TF names.")

    out_cr_names: list[str] = []
    cr_rows: list[dict[str, object]] = []
    kept_cr_indices: list[int] = []
    dropped_cr_count = 0
    for human_cr_idx, human_cr_name in enumerate(human_cr):
        if orthology_csv is not None:
            mapped_name, match_type = map_cr_name_to_gar_by_orthology(
                human_cr_name,
                orthology_human_to_gar_all,
            )
            keep_row = args.keep_unmatched_cr or match_type != "no_orthology_match_kept_human_name"
        else:
            mapped_name, match_type = map_cr_name_to_gar(human_cr_name, gar_gene_set)
            keep_row = args.keep_unmatched_cr or match_type != "no_gar_match_kept_human_name"
        if keep_row:
            out_cr_names.append(canonicalize_output_name(mapped_name))
            kept_cr_indices.append(human_cr_idx)
        else:
            dropped_cr_count += 1
        cr_rows.append(
            {
                "source_human_cr": human_cr_name,
                "output_cr_name": mapped_name,
                "match_type": match_type,
                "kept_in_output": keep_row,
            }
        )

    if not out_cr_names:
        raise ValueError("No GAR-supported CR rows remained after filtering.")

    out_cr_tf = np.column_stack(out_cr_tf_columns).astype(np.uint8, copy=False)
    out_cr_tf = out_cr_tf[np.asarray(kept_cr_indices, dtype=int), :]
    out_tfs_arr = np.asarray(out_tfs, dtype=float).reshape(-1, 1)

    savemat_compat(
        out_crinfo,
        {
            "CRName": as_column_cell(out_cr_names),
            "CR_TF": out_cr_tf,
            "C_TFName": as_column_cell(out_ctf),
            "TFS": out_tfs_arr,
        },
    )

    write_tsv(
        out_tf_map,
        tf_rows,
        ["source_human_tf", "gar_tf_name", "source_column_index_1based", "tfs_value"],
    )
    write_tsv(
        out_cr_map,
        cr_rows,
        ["source_human_cr", "output_cr_name", "match_type", "kept_in_output"],
    )
    write_tsv(
        out_tfs_compare,
        tfs_rows,
        [
            "source_human_tf",
            "gar_tf_name",
            "source_column_index_1based",
            "human_tfs_value",
            "gar_tfs_value",
            "final_tfs_value",
            "tfs_source",
            "abs_delta_final_vs_human",
        ],
    )
    write_name_list(out_ctfname_list, out_ctf)
    write_name_list(out_crname_list, out_cr_names)

    match_types: dict[str, int] = defaultdict(int)
    for row in cr_rows:
        match_types[str(row["match_type"])] += 1

    print(f"[DONE] Wrote {out_crinfo}")
    print(f"[INFO] CRInfo_gar dimensions: CRs={len(out_cr_names)} TFs={len(out_ctf)}")
    if orthology_csv is not None:
        print(f"[INFO] Orthology CSV used for conservation gating: {orthology_csv}")
        print(f"[INFO] Unique orthology TF mappings retained: {len(gar_tf_diagnostics)}")
        print(f"[INFO] Unique orthology gene mappings seen: {len(orthology_cr_diagnostics)}")
    print(f"[INFO] Human TF columns retained: {len(set(r['source_human_tf'] for r in tf_rows))}")
    print(f"[INFO] GAR-computed TFS values: {gar_tfs_count}")
    print(f"[INFO] Human TFS fallbacks kept: {human_fallback_count}")
    print(f"[INFO] Dropped unmatched human-only CR rows: {dropped_cr_count}")
    print(f"[INFO] CR labels mapped exactly/heuristically:")
    for match_type in sorted(match_types):
        print(f"  - {match_type}: {match_types[match_type]}")
    print(f"[INFO] Wrote TF diagnostics: {out_tf_map}")
    print(f"[INFO] Wrote CR diagnostics: {out_cr_map}")
    print(f"[INFO] Wrote TFS comparison: {out_tfs_compare}")
    print(f"[INFO] Wrote C_TFName list: {out_ctfname_list}")
    print(f"[INFO] Wrote CRName list: {out_crname_list}")


if __name__ == "__main__":
    main()
