"""Generated metadata fixtures for portable model/inference binding; no model/data execution."""
from pathlib import Path
import hashlib
import importlib.util
import json
import pytest


def helpers():
    source = Path(__file__).resolve().parents[1] / 'src/incomplete_panel_cytometry/_execution.py'
    spec = importlib.util.spec_from_file_location('freeze_binding_guard', source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert hasattr(module, 'verify_model_protocol'), 'Model/protocol binding guard is missing'
    assert hasattr(module, 'verify_inference_identity'), 'Inference/model binding guard is missing'
    return module


def fixture(tmp_path):
    protocol = tmp_path / 'protocol.json'
    protocol.write_text('{"fixture":true}', encoding='utf-8')
    digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    models = tmp_path / 'models_freeze.json'
    models.write_text(json.dumps({'protocol_sha256': digest(protocol), 'models': {}}), encoding='utf-8')
    receipt = {'models_freeze_sha256': digest(models), 'protocol_sha256': digest(protocol)}
    return protocol, models, receipt, digest


def test_accepts_matching_metadata_without_loading_model_parameters(tmp_path):
    module = helpers()
    protocol, models, receipt, _ = fixture(tmp_path)
    module.verify_model_protocol(models, protocol)
    module.verify_inference_identity(receipt, models, protocol)


@pytest.mark.parametrize('change', ['model_digest', 'protocol_digest', 'model_protocol', 'missing_model_identity'])
def test_rejects_mismatched_frozen_inputs(tmp_path, change):
    module = helpers()
    protocol, models, receipt, digest = fixture(tmp_path)
    if change == 'model_digest':
        receipt['models_freeze_sha256'] = '0' * 64
    elif change == 'protocol_digest':
        receipt['protocol_sha256'] = '0' * 64
    elif change == 'model_protocol':
        models.write_text(json.dumps({'protocol_sha256': '0' * 64, 'models': {}}), encoding='utf-8')
        receipt['models_freeze_sha256'] = digest(models)
        with pytest.raises(ValueError):
            module.verify_model_protocol(models, protocol)
    else:
        del receipt['models_freeze_sha256']
    with pytest.raises(ValueError):
        module.verify_inference_identity(receipt, models, protocol)
