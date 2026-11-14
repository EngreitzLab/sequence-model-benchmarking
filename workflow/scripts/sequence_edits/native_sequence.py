"""Task12 fixed-left-boundary assembly and content hashing, ported unchanged."""

import hashlib
from pathlib import Path

def digest_bytes(value):
    return hashlib.sha256(value).hexdigest()


def digest_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def assemble(fetch, start, length, edit_start, ref, alt, recenter=0):
    """Apply one contained edit with a fixed left boundary and native right flank."""
    left = start + recenter
    end = edit_start + len(ref)
    delta = len(alt) - len(ref)
    right = left + length - delta
    if not (left <= edit_start <= end <= right):
        raise ValueError("Edit is not completely contained")
    if fetch(edit_start, end) != ref:
        raise ValueError(f"Reference mismatch at {edit_start}")
    sequence = fetch(left, edit_start) + alt + fetch(end, right)
    if len(sequence) != length:
        raise ValueError("Incorrect assembled input length")
    segments = [
        [left, edit_start, 0, edit_start - left],
        [end, right, edit_start - left + len(alt), length],
    ]
    if len(ref) == len(alt) and ref:
        segments.insert(1, [edit_start, end, edit_start - left, end - left])
    return sequence, {
        "reference_start": left,
        "reference_end": right,
        "segments": segments,
        "deleted_reference": [edit_start, end] if len(ref) != len(alt) else [],
        "inserted_sequence": [edit_start - left, edit_start - left + len(alt)],
        "edit_delta": delta,
    }


