# Environments

Core numerical versions are pinned in `core-requirements.txt` and package metadata. The bounded packaging check uses a separate disposable Python 3.13 environment. Its exact resolved distribution set is recorded in `core-tested.lock`; this is a packaging environment, not evidence of rerunning scientific fits.

Optional original public comparator: scvi-tools 1.4.2 and PyTorch 2.11.0+cu128 were present in the historical scientific runtime. They are not core dependencies. The CUDA build additionally needs a compatible NVIDIA driver; a CPU build is not a claim of identical historical accelerator execution. Install optional components only through the appropriate official package indexes for your platform. No automated GPU install or model fitting is performed by this candidate.

Stage-specific comparator/adaptor modules are deliberately separate. Import those modules only in a matching optional environment and use trusted, authorized local model artifacts. Do not load unknown checkpoint/pickle objects. Original stochastic recipes, caps, seeds, observed-feature losses and paired-draw ordering must not be replaced by a short packaging fixture.
