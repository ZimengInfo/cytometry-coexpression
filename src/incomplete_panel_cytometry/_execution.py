"""Minimal execution-path safety for recovered scripts; no scientific calculations."""
import hashlib
import json
from pathlib import Path


def external_output(value, protected_root):
    """Create a new output directory outside the caller's immutable release tree."""
    output = Path(value).expanduser().resolve()
    protected = Path(protected_root).resolve()
    if output.is_relative_to(protected):
        raise ValueError('Output must be outside the release tree and its fixed baselines')
    output.mkdir(parents=True, exist_ok=False)
    return output


def _verified_identity(models_freeze_path, protocol_path):
    """Read freeze metadata and protocol bytes, never model files or events."""
    models_freeze_bytes = Path(models_freeze_path).read_bytes()
    freeze = json.loads(models_freeze_bytes)
    protocol_sha256 = hashlib.sha256(Path(protocol_path).read_bytes()).hexdigest()
    if not isinstance(freeze, dict) or freeze.get('protocol_sha256') != protocol_sha256:
        raise ValueError('Models freeze protocol_sha256 is missing or differs from the selected protocol')
    return hashlib.sha256(models_freeze_bytes).hexdigest(), protocol_sha256


def verify_model_protocol(models_freeze_path, protocol_path):
    """Reject missing or mismatched protocol identity in freeze metadata."""
    _verified_identity(models_freeze_path, protocol_path)


def verify_inference_identity(receipt, models_freeze_path, protocol_path):
    """Require inference to identify the selected model freeze and protocol."""
    models_freeze_sha256, protocol_sha256 = _verified_identity(models_freeze_path, protocol_path)
    if not isinstance(receipt, dict):
        raise ValueError('Inference receipt must be a JSON object')
    if receipt.get('models_freeze_sha256') != models_freeze_sha256:
        raise ValueError('Inference models_freeze_sha256 is missing or differs from the selected models freeze')
    if receipt.get('protocol_sha256') != protocol_sha256:
        raise ValueError('Inference protocol_sha256 is missing or differs from the selected protocol')
