"""Check gallery selection without executing CLI workflows or notebook cells."""
import contextlib
import io
import os
from pathlib import Path
import runpy
import sys
import tempfile
from types import SimpleNamespace
from unittest.mock import patch


def test_gallery_scientific_opt_in():
    script = Path(__file__).resolve().parents[1] / 'examples/check_gallery.py'
    for scientific in (False, True):
        seen = []
        nbformat = SimpleNamespace(
            read=lambda path, **kwargs: seen.append(str(path)) or SimpleNamespace(metadata={}),
            write=lambda *args: None)
        nbclient = SimpleNamespace(NotebookClient=lambda *args, **kwargs: SimpleNamespace(execute=lambda: None))
        with tempfile.TemporaryDirectory() as folder, patch.dict(os.environ), patch.dict(
                sys.modules, nbformat=nbformat, nbclient=nbclient), patch(
                'subprocess.run') as command, patch.object(
                sys, 'argv', [str(script), str(Path(folder)/'gallery')] + (['--scientific'] if scientific else [])), contextlib.redirect_stdout(io.StringIO()):
            try:
                runpy.run_path(str(script), run_name='__main__')
            except SystemExit as error:
                assert error.code == 0
            assert len(seen) == (7 if scientific else 4)
            assert command.call_count == (4 if scientific else 3)
            assert any('precursor.ipynb' in path for path in seen) == scientific
            assert any('vaccination.ipynb' in path for path in seen) == scientific
            assert any('repertoire_evidence.ipynb' in path for path in seen)
            assert any('clustering.ipynb' in path for path in seen)
            assert all('accuracy.ipynb' not in path for path in seen)


def test_gallery_links_to_executed_lessons():
    import json
    import re

    root = Path(__file__).resolve().parents[1]
    gallery = (root / "docs/notebooks.rst").read_text()
    lessons = re.findall(r'href="notebooks/(\w+)\.html"', gallery)
    assert set(lessons) == {"annotation", "comparison", "clustering",
                            "repertoire_evidence", "vdjdb_annotation", "gene_usage", "paired_neighbors"}
    for lesson in lessons:
        page = root / "docs/notebooks" / f"{lesson}.ipynb"
        assert page.read_bytes() == (root / "examples" / page.name).read_bytes()
        cells = [c for c in json.loads(page.read_text())["cells"] if c["cell_type"] == "code"]
        assert cells and all(c["execution_count"] is not None for c in cells)
        outputs = [o for c in cells for o in c["outputs"]]
        assert outputs and all(o["output_type"] != "error" for o in outputs)
