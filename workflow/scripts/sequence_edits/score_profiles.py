"""Save Task 12 native profiles, with atomic per-input resume and no aggregation."""

import argparse
import gzip
import json
import os
from pathlib import Path
import signal
import sys
import time
from zipfile import ZipFile, ZIP_DEFLATED

import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from native_sequence import digest_bytes, digest_file, reverse_complement
from common import provenance as shared_provenance

STOP = False


def stop_requested(signum, frame):
    global STOP
    STOP = True


def atomic_json(path, value):
    tmp = path.with_suffix(f".partial-{os.getpid()}")
    tmp.write_text(json.dumps(value, sort_keys=True, indent=2) + "\n")
    os.replace(tmp, path)


def save_profile(path, arrays, metadata):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(f".partial-{os.getpid()}")
    with ZipFile(
        tmp, "w", compression=ZIP_DEFLATED, compresslevel=1, allowZip64=True
    ) as z:
        for key, value in {
            **arrays,
            "metadata": np.asarray(json.dumps(metadata, sort_keys=True)),
        }.items():
            with z.open(key + ".npy", "w", force_zip64=True) as member:
                np.lib.format.write_array(member, value, allow_pickle=False)
    os.replace(tmp, path)


def validate_arrays(arrays, config):
    assert set(arrays) == set(config["tracks"])
    for head, indices in config["tracks"].items():
        a = arrays[head]
        if (
            a.shape != (config["output_bins"], len(indices))
            or a.dtype != np.float32
            or not np.isfinite(a).all()
        ):
            raise ValueError(f"Invalid {head} output: {a.shape}, {a.dtype}")


def load_profile(path, metadata, config):
    with np.load(path, allow_pickle=False) as f:
        if json.loads(str(f["metadata"])) != metadata:
            raise ValueError(f"Checkpoint provenance mismatch: {path}")
        arrays = {key: f[key] for key in config["tracks"]}
    validate_arrays(arrays, config)
    return arrays


def onehot(sequence):
    table = np.zeros((256, 4), dtype=np.float32)
    for i, c in enumerate(b"ACGT"):
        table[c, i] = 1
    return table[np.frombuffer(sequence.encode(), dtype=np.uint8)][None]


def checkpoint_signature(path):
    """Bind a file checkpoint or all SavedModel files to their content."""
    path = Path(path)
    if path.is_file():
        return {"path": str(path), "sha256": digest_file(path)}
    if path.is_dir():
        files = {str(p.relative_to(path)): digest_file(p)
                 for p in sorted(path.rglob("*")) if p.is_file()}
        if not files:
            raise ValueError(f"Empty checkpoint directory: {path}")
        return {"path": str(path), "files": files}
    raise FileNotFoundError(path)


def backend(config, checkpoint):
    model_name = config["model"]
    if model_name == "cerberus":
        from cerberus_backend import backend as cerberus_backend
        return cerberus_backend(config, checkpoint)
    if model_name == "ag":
        import torch
        from alphagenome_pytorch import AlphaGenome

        if not torch.cuda.is_available():
            raise RuntimeError("A CUDA GPU is required")
        torch.set_num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK", "1")))
        model = AlphaGenome.from_pretrained(checkpoint, device="cuda").eval()

        def predict(sequence):
            with torch.inference_mode():
                x = torch.from_numpy(onehot(sequence)).to("cuda")
                result = model(
                    x,
                    torch.zeros(1, dtype=torch.long, device="cuda"),
                    resolutions=(1,),
                    heads=tuple(config["tracks"]),
                )
                return {
                    head: result[head][1][0, :, indices].float().cpu().numpy()
                    for head, indices in config["tracks"].items()
                }

        return predict
    import tensorflow as tf

    devices = tf.config.list_physical_devices("GPU")
    if not devices:
        raise RuntimeError("A TensorFlow CUDA GPU is required")
    for device in devices:
        tf.config.experimental.set_memory_growth(device, True)
    print("TensorFlow", tf.__version__, "GPU", devices, flush=True)
    if model_name == "enformer":
        model = tf.saved_model.load(checkpoint).model
        indices = tf.constant(config["tracks"]["human"])

        @tf.function(
            input_signature=[tf.TensorSpec((1, config["input_length"], 4), tf.float32)]
        )
        def forward(x):
            return tf.gather(model.predict_on_batch(x)["human"], indices, axis=-1)

        return lambda sequence: {
            "human": forward(onehot(sequence))[0].numpy().astype(np.float32)
        }
    from baskerville.seqnn import SeqNN

    params = json.loads(Path(config["borzoi_params"]).read_text())["model"]
    params["augment_rc"] = False
    params["augment_shift"] = 0
    model = SeqNN(params)
    model.restore(checkpoint, head_i=0)
    model.build_slice(config["tracks"]["human"])

    @tf.function(
        input_signature=[tf.TensorSpec((1, config["input_length"], 4), tf.float32)]
    )
    def forward(x):
        return model.model(x, training=False)

    return lambda sequence: {
        "human": forward(onehot(sequence))[0].numpy().astype(np.float32)
    }


def run(args):
    signal.signal(signal.SIGTERM, stop_requested)
    signal.signal(signal.SIGINT, stop_requested)
    config = json.loads(args.manifest.read_text())
    if not config["checkpoints"]:
        raise ValueError("No checkpoints supplied; inference remains unconfigured")
    for row in config["sequences"]:
        if not Path(row["path"]).is_absolute():
            row["path"] = str(args.manifest.parent / row["path"])
    args.output.mkdir(parents=True, exist_ok=True)
    fingerprint = digest_file(args.manifest)
    provenance = {
        "manifest": str(args.manifest),
        "manifest_sha256": fingerprint,
        "scorer_sha256": digest_file(Path(__file__)),
        "helper_sha256": digest_file(Path(__file__).parent / "native_sequence.py"),
        "cerberus_backend_sha256": digest_file(Path(__file__).parent / "cerberus_backend.py"),
        "checkpoints": [checkpoint_signature(p) for p in config["checkpoints"]],
        "params_sha256": {key: digest_file(config[key]) for key in ["borzoi_params", "cerberus_params"]
                          if config.get(key)},
    }
    provenance_file = args.output / "run_settings.json"
    if provenance_file.exists():
        if json.loads(provenance_file.read_text()) != provenance:
            raise ValueError("Run configuration changed; use a new result directory")
    else:
        atomic_json(provenance_file, provenance)
    first = config["sequences"][0]
    completed = 0
    total = len(config["checkpoints"]) * (len(config["sequences"]) * 2 + 1)
    for checkpoint_index, checkpoint in enumerate(config["checkpoints"]):
        if STOP:
            return 75
        predict = None
        # Zero-shift reference and identity controls precede the alternate sequences.
        tasks = [(first, "forward", "profile"), (first, "forward", "identity_repeat")]
        tasks.extend(
            (row, orientation, "profile")
            for row in config["sequences"]
            for orientation in config["orientations"]
            if not (row == first and orientation == "forward")
        )
        for row, orientation, purpose in tasks:
            if STOP:
                return 75
            uid = row["sequence_id"]
            metadata = {
                "manifest_sha256": fingerprint,
                "checkpoint": checkpoint_index,
                "sequence_id": uid,
                "orientation": orientation,
                "purpose": purpose,
            }
            path = (
                args.output
                / "profiles"
                / str(checkpoint_index)
                / orientation
                / uid[:2]
                / (uid + (".identity" if purpose == "identity_repeat" else "") + ".npz")
            )
            if path.exists():
                arrays = load_profile(path, metadata, config)
            else:
                if predict is None:
                    predict = backend(config, checkpoint)
                with gzip.open(row["path"], "rt") as f:
                    sequence = f.read()
                if (
                    len(sequence) != config["input_length"]
                    or digest_bytes(sequence.encode()) != uid
                ):
                    raise ValueError(f"Input integrity failure: {row['path']}")
                if orientation == "reverse_complement":
                    sequence = reverse_complement(sequence)
                started = time.monotonic()
                arrays = predict(sequence)
                validate_arrays(arrays, config)
                save_profile(path, arrays, metadata)
                print(
                    json.dumps(
                        {
                            "checkpoint": checkpoint_index,
                            "sequence": uid,
                            "orientation": orientation,
                            "purpose": purpose,
                            "seconds": round(time.monotonic() - started, 3),
                        }
                    ),
                    flush=True,
                )
            if purpose == "identity_repeat":
                expected_path = path.with_name(uid + ".npz")
                expected_meta = {**metadata, "purpose": "profile"}
                expected = load_profile(expected_path, expected_meta, config)
                for head in arrays:
                    np.testing.assert_allclose(
                        arrays[head], expected[head], rtol=1e-5, atol=1e-6
                    )
                atomic_json(
                    args.output / f"identity_{checkpoint_index}.json",
                    {"passed": True, "sequence_id": uid, "rtol": 1e-5, "atol": 1e-6},
                )
            completed += 1
            atomic_json(
                args.output / "progress.json",
                {
                    "complete": completed,
                    "expected": total,
                    "checkpoint": checkpoint_index,
                    "last_sequence": uid,
                    "unix_time": time.time(),
                },
            )
            del arrays
        if predict is not None:
            del predict
            if config["model"] == "borzoi":
                import tensorflow as tf
                import gc

                tf.keras.backend.clear_session()
                gc.collect()
    if STOP:
        return 75
    assert completed == total
    atomic_json(
        args.output / "complete.json",
        {
            "complete": completed,
            "expected": total,
            "manifest_sha256": fingerprint,
            "technical_checks": "All files readable; correct shape, finite float32 values, provenance, and identity controls",
        },
    )
    shared_provenance.write(args.output, step="sequence_edits_native_profiles",
        inputs={"manifest": args.manifest}, outputs={"complete": args.output / "complete.json"},
        parameters=provenance, code=[__file__, Path(__file__).parent / "native_sequence.py",
            Path(__file__).parent / "cerberus_backend.py"])
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    sys.exit(run(parser.parse_args()))
