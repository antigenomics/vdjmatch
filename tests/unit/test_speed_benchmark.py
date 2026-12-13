"""Check orchestration on synthetic counts without running the assays."""
import csv
from pathlib import Path
import runpy
import sys
from types import SimpleNamespace

import pytest


def test_cluster_only_preserves_work_and_counts_actual_rows(tmp_path, monkeypatch):
    script = Path(__file__).parents[2] / "bench/speed.py"
    if not script.exists() or sys.platform == "win32":
        pytest.skip("checkout-only POSIX timing harness")
    main = runpy.run_path(str(script))["main"]
    measure = main.__globals__["measure"]
    wall, cpu, peak = measure([sys.executable, "-c", "print('x'*200000)"])
    assert wall > 0 and cpu >= 0 and peak > 0
    existing = tmp_path / "existing"
    existing.write_text("safe")
    output = tmp_path / "report.tsv"
    calls = []

    def prepare(command, *, check):
        calls.append(command[1])
        assert check
        path = Path(command[command.index("--output") + 1])
        if command[1] == "cohort":
            path.write_text("id\n" + "a\n" * len(calls))
        else:
            assert 0 < int(command[command.index("--threads") + 1]) < 999999
            path.touch()

    monkeypatch.setitem(main.__globals__, "subprocess", SimpleNamespace(run=prepare))
    monkeypatch.setitem(main.__globals__, "measure", lambda command: (1, 1, 1))
    main(["--work", str(tmp_path), "--output", str(output), "--threads", "999999",
          "--vdjdb", "example", "--only", "cluster"])
    assert calls == ["cohort", "dist"] * 2
    assert existing.read_text() == "safe"
    with output.open() as stream:
        assert [int(r["size"]) for r in csv.DictReader(stream, delimiter="\t")] == [1, 3]
