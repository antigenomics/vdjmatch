"""Exercise the installed VDJtools → VDJmatch Pgen CLI workflow."""
from vdjtools.model.bundled import bundled_model_path
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import polars as pl


def run(root, command, *args, error=None):
    launcher = Path(sys.executable).parent / command
    result = subprocess.run(
        [launcher, *map(str, args)], cwd=root, capture_output=True, text=True, timeout=60,
    )
    if error is None:
        assert result.returncode == 0, (result.args, result.stdout, result.stderr)
    else:
        assert result.returncode != 0 and error in result.stderr, result.stderr
        assert "Traceback" not in result.stderr


def main():
    with TemporaryDirectory(prefix="vdjmatch-wheel-pgen-") as workdir:
        root = Path(workdir)
        run(root, "vdjtools", "generate", "--model", "TRB", "--number", "16",
            "--seed", "42", "--productive", "--out", "draws.parquet")
        raw = pl.read_parquet(root / "draws.parquet")
        assert raw.height == 16
        raw.write_csv(root / "draws.tsv", separator="\t")
        pgen = ("pgen", "--model", "TRB", "--type", "aa", "--column", "junction_aa")
        genes = ("--v-col", "v_call", "--j-col", "j_call")
        for table, threads, out in (("draws.tsv", 1, "tsv-scored"),
                                    ("draws.parquet", 1, "parquet-serial"),
                                    ("draws.parquet", 2, "parquet-parallel")):
            run(root, "vdjtools", *pgen, table, *genes, "--threads", threads,
                "--out", f"{out}.parquet")
        serial = pl.read_parquet(root / "parquet-serial.parquet")
        parallel = pl.read_parquet(root / "parquet-parallel.parquet")
        assert parallel.equals(serial)
        assert serial.drop("pgen").equals(raw)
        assert serial["pgen"].equals(pl.read_parquet(root / "tsv-scored.parquet")["pgen"])

        for option in ("--v-col", "--j-col"):
            run(root, "vdjtools", *pgen, "draws.parquet", option, "missing",
                error=f"{option} 'missing' not found")
        run(root, "vdjtools", *pgen, "draws.parquet", "--threads", "-1",
            error="--threads must be non-negative")

        model = bundled_model_path("TRB", organism="human")
        for source, threads, prefix in (("draws.tsv", 1, "raw"),
                                        ("parquet-parallel.parquet", 2, "upstream-scored")):
            run(root, "vdjmatch", "pgen", source, *(() if prefix == "raw" else ("--model-path", model)),
                "--species", "human", "--locus", "TRB", "--features-only",
                "--threads", threads, "--output-prefix", prefix)
        direct = pl.read_parquet(root / "raw.features.parquet")
        composed = pl.read_parquet(root / "upstream-scored.features.parquet")
        assert direct.height > 0 and composed.equals(direct)
        manifest = json.loads((root / "upstream-scored.manifest.json").read_text())
        assert manifest["model"]["collapse_alleles"] is False
        assert manifest["input_pgen_ignored"] and manifest["counts"]["input_rows"] == 16


if __name__ == "__main__":
    main()
