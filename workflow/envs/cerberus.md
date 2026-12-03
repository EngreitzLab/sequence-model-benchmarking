# Cerberus runtime

The manuscript Cerberus scores (CRISPRi Task 14 and the sequence-edit Task 12
profiles) were produced in this runtime, not in `inference.yaml`. CPU
preparation (`cerberus_prepare.py`, `select_tracks.py --model cerberus`) runs
in the analysis environment; only `cerberus_score.py` needs this runtime.

| Component | Validated version |
|---|---|
| Container | Apptainer image of `pytorch/pytorch:2.11.0-cuda12.8-cudnn9-runtime`, OCI digest `sha256:eee11b3b3872a8c838e35ef48f08b2d5def2080902c7f666831310ca1a0ef2be` (`pytorch_2.11.0_cu128.sif`) |
| Python | 3.12.3 (image) |
| PyTorch | 2.11.0+cu128 (image; not reinstalled in the venv) |
| Triton | 3.6.0 (image) |
| Baskerville | calico/baskerville `7d4973ea33d9ecd39a4c3c7b8afd747bd5e6dd61`, editable install as `0.0.0+7d4973e`; source hashes in `resources/reference/scoring/cerberus_source_hashes.json` |
| mamba-ssm | 2.3.2.post1 with the Baskerville Dockerfile patches |
| Other venv packages | numpy 2.5.4, pandas 3.0.6, scipy 1.18.1, h5py 3.16.0, pysam 0.24.1 |
| GPU | One Hopper GPU (Sherlock `GPU_GEN:HPR`); the Task 14 pilot peaked at 30.6 GB GPU memory and about 17 GiB host memory |

## Build record

The host supports manylinux_2_17 while PyTorch 2.11 needs manylinux_2_28, so
the stack runs inside the image. The venv was built inside the image, in a
Slurm job, following the Baskerville Dockerfile:

1. `python -m uv venv --system-site-packages --seed <runtime>/venv`, which
   exposes the image's PyTorch and Triton.
2. `pip install --upgrade pip uv Cython setuptools_scm 'setuptools<82' wheel ninja platformdirs 'filelock<4' 'click<8.4,!=8.3.0'`.
3. `uv pip install -e '<baskerville>[cuda]' 'setuptools<82' 'filelock<4' 'click<8.4,!=8.3.0' --no-build-isolation`
   with `SETUPTOOLS_SCM_PRETEND_VERSION_FOR_BASKERVILLE=0.0.0+7d4973e`,
   `MAMBA_SKIP_CUDA_BUILD=TRUE` and an override file that excludes `torch`,
   `triton` and `quack-kernels` (`<name>; sys_platform == "never"`).
4. Apply `dockerfiles/patches/*.patch` of the Baskerville checkout to the
   installed `mamba_ssm` (`patch -p1 --fuzz=0`).
5. `pip check` accepts only the Dockerfile's unused `quack-kernels`
   exclusion; imports of `mamba_ssm` and `baskerville.seqnn.SeqNN` passed.

The runtime lacks PyArrow and pyfaidx; the scorer reads compressed JSON and
uses the repository's indexed FASTA reader, so neither is needed. The
complete package lock and setup script are research-workspace records; this
file is the repository's record. Fresh installation has not been tested.

## Configuration

Set `software.cerberus_command` in `config/local.yaml` to the command prefix
that runs a Python interpreter of this runtime. It replaces
`software.inference_python` in the manuscript and cohort Cerberus GPU rules;
unset, those rules use `software.inference_python`. The prefix is inserted
verbatim before the script path, so quote any path containing spaces.

```yaml
software:
  cerberus_command: >-
    apptainer exec --cleanenv --no-home --nv --bind /data,/software
    /software/cerberus/pytorch_2.11.0_cu128.sif /software/cerberus/venv/bin/python -B
```

Bind every directory holding the repository, configured references,
checkpoints and outputs. `--cleanenv` drops the rule's thread variables, and
the scorer then uses two threads, as in Task 14. The Task 14 jobs staged the
image to node-local scratch before `apptainer exec`, which changes only I/O.
