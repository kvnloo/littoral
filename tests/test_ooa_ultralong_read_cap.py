"""Ultra-long reads must not inflate OOA ANI once a fragment exceeds the 4096 evidence cap."""
from __future__ import annotations

import os
import random
import subprocess
from pathlib import Path

import pytest

import littoral

RC = str.maketrans("ACGT", "TGCA")
TOTAL_BP = 8_000_000


def _littoral_bin() -> str:
    return os.environ.get("LITTORAL_BIN", os.environ.get("LITTORAL_NATIVE_BIN", str(littoral.get_binary())))


def _mutate(rng: random.Random, seq: str, rate: float) -> str:
    return "".join(rng.choice("ACGT".replace(c, "")) if rng.random() < rate else c for c in seq)


def _build(tmp_path: Path, genomes: list[tuple[int, str]]) -> Path:
    mf = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name"]
    tf = ["taxid\tparent_taxid\trank\tname", "10\t10\tfamily\tF10", "101\t10\tgenus\tG101"]
    for tid, seq in genomes:
        fa = tmp_path / f"{tid}.fa"
        fa.write_text(f">{tid}\n{seq}\n")
        mf.append(f"g{tid}\t{fa}\t{tid}\t{tid}\t101\t10\tbacteria\t{len(seq)}\tSp_{tid}")
        tf.append(f"{tid}\t101\tspecies\tSp_{tid}")
    (tmp_path / "m.tsv").write_text("\n".join(mf) + "\n")
    (tmp_path / "t.tsv").write_text("\n".join(tf) + "\n")
    ix = tmp_path / "panel.lit"
    subprocess.run([_littoral_bin(), "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy",
                    str(tmp_path / "t.tsv"), "--out", str(ix), "--threads", "2"], check=True, capture_output=True)
    return ix


def _profile(tmp_path: Path, ix: Path, rng: random.Random, sample: str, read_len: int) -> dict[str, dict[str, str]]:
    fq = tmp_path / f"r{read_len}.fq"
    with open(fq, "w") as fh:
        for i in range(TOTAL_BP // read_len):
            pos = rng.randrange(0, len(sample) - read_len)
            s = sample[pos : pos + read_len]
            if i & 1:
                s = s.translate(RC)[::-1]
            fh.write(f"@r{i}\n{s}\n+\n{'I' * read_len}\n")
    od = tmp_path / f"o{read_len}"
    subprocess.run([_littoral_bin(), "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od),
                    "--threads", "2"], check=True, capture_output=True)
    lines = (od / "species.tsv").read_text().splitlines()
    hdr = lines[0].split("\t")
    return {d["species_taxid"]: d for d in (dict(zip(hdr, ln.split("\t"))) for ln in lines[1:])}


@pytest.mark.parametrize("shared", [False, True], ids=["species_unique", "shared_species"])
def test_ultralong_reads_keep_ani_and_reject_diverged_relative(tmp_path: Path, shared: bool):
    rng = random.Random(4096)
    ref = "".join(rng.choices("ACGT", k=1_000_000))
    # A second species 0.05% away turns every read into a multi-species fragment (deferred OOA accumulator).
    genomes = [(1001, ref)] + ([(1002, _mutate(rng, ref, 0.0005))] if shared else [])
    ix = _build(tmp_path, genomes)
    sample = _mutate(rng, ref, 0.06)  # true ANI 0.94, below the 0.95 species boundary

    for read_len in (20_000, 200_000):  # below and above the per-fragment evidence cap
        rows = _profile(tmp_path, ix, rng, sample, read_len)
        assigned = {tid: row for tid, row in rows.items() if float(row["estimated_reads"]) > 0.0}
        assert assigned, f"no species was assigned reads at {read_len} bp"
        assert [tid for tid, row in rows.items() if row["called"] != "0"] == [], (read_len, rows)
        for tid, row in assigned.items():
            assert abs(float(row["estimated_ani"]) - 0.94) < 0.005, (read_len, tid, row["estimated_ani"])
