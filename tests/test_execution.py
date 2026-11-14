"""Packaging-only output safety, using disposable generated directories."""
import importlib.util
from pathlib import Path
import pytest


def test_output_is_fresh_and_outside_release(tmp_path):
    source = Path(__file__).resolve().parents[1] / 'src/incomplete_panel_cytometry/_execution.py'
    assert source.is_file(), 'The required portable output guard is not implemented'
    spec = importlib.util.spec_from_file_location('candidate_output_guard', source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    protected = tmp_path / 'release'
    protected.mkdir()
    with pytest.raises(ValueError):
        module.external_output(protected / 'new_results', protected)
    out = tmp_path / 'new_output'
    assert module.external_output(out, protected) == out.resolve()
    (out / 'untouched.txt').write_text('preserve', encoding='utf-8')
    with pytest.raises(FileExistsError):
        module.external_output(out, protected)
    assert (out / 'untouched.txt').read_text() == 'preserve'
