"""CPU-only assembly, native-profile resume and reduction contract tests."""

import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from sequence_edits import prepare_inference, score_profiles, reduce_profiles
from common import provenance


def test_fixed_boundary_and_identity_assembly():
    from sequence_edits.native_sequence import assemble
    reference = "ACGT" * 30
    fetch = lambda a,b: reference[a:b]
    original, _ = assemble(fetch, 10, 40, 20, reference[20:24], reference[20:24])
    assert original == reference[10:50]
    inserted, mapping = assemble(fetch, 10, 40, 20, reference[20:24], "AAAAAA")
    assert inserted == reference[10:20] + "AAAAAA" + reference[24:48]
    assert mapping["reference_start"] == 10 and mapping["reference_end"] == 48
    deleted, mapping = assemble(fetch, 10, 40, 20, reference[20:24], "A")
    assert deleted == reference[10:20] + "A" + reference[24:53]
    assert mapping["reference_end"] == 53


@pytest.fixture
def native_run(tmp_path, monkeypatch):
    sequence = "ACGT" * 8
    import hashlib
    uid = hashlib.sha256(sequence.encode()).hexdigest()
    path = tmp_path / "sequence.txt.gz"
    with gzip.open(path,"wt") as handle:
        handle.write(sequence)
    checkpoint = tmp_path / "checkpoint"
    checkpoint.write_bytes(b"frozen checkpoint")
    manifest = {"model":"enformer", "study":"ve", "input_length":32, "output_bins":8,
        "effective_input_length":32, "output_crop_bp":0, "bin_width":4,
        "tracks":{"human":[4718]}, "selected_tracks":[{"track_index":4718}],
        "checkpoints":[str(checkpoint)], "orientations":["forward","reverse_complement"],
        "sequences":[{"sequence_id":uid,"path":"sequence.txt.gz","length":32}]}
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(json.dumps(manifest))
    monkeypatch.setattr(score_profiles, "backend", lambda config,checkpoint: lambda seq: {"human":np.ones((8,1),np.float32)})
    monkeypatch.setattr(score_profiles, "STOP", False)
    out = tmp_path / "profiles"
    args = argparse.Namespace(manifest=manifest_path,output=out)
    assert score_profiles.run(args) == 0
    return tmp_path, args, uid, checkpoint


def test_native_identity_resume_and_content_binding(native_run):
    tmp_path, args, uid, checkpoint = native_run
    assert json.loads((args.output/"identity_0.json").read_text())["passed"]
    assert score_profiles.run(args) == 0
    checkpoint.write_bytes(b"changed checkpoint")
    with pytest.raises(ValueError,match="configuration changed"):
        score_profiles.run(args)


def test_saved_model_signature_hashes_variables(tmp_path):
    saved = tmp_path/"saved_model"
    (saved/"variables").mkdir(parents=True)
    (saved/"saved_model.pb").write_bytes(b"graph")
    variable = saved/"variables/variables.data-00000-of-00001"
    variable.write_bytes(b"weights")
    original = score_profiles.checkpoint_signature(saved)
    variable.write_bytes(b"mutated")
    assert score_profiles.checkpoint_signature(saved) != original


def test_native_reduction_and_manifest_rejection(native_run, monkeypatch):
    tmp_path, args, uid, _ = native_run
    obs = tmp_path/"obs"
    obs.mkdir()
    pd.DataFrame([dict(allele_id="a",hg38_start=14,hg38_ref="G",hg38_alt="G")]).to_csv(obs/"variant_effects_alleles.tsv",sep="\t",index=False)
    assoc = [dict(allele_id="a",edit_id="e",reference_start=0,reference_sequence_id=uid,
        alternate_sequence_id=uid,edit_in_wrapper_input=True,edit_in_effective_context=True,
        observed=True,tss_deleted=False)]
    associations=tmp_path/"associations.json"
    associations.write_text(json.dumps(assoc))
    annotation=tmp_path/"annotation.json"
    annotation.write_text(json.dumps({"tss":{"hg38":16},"hg38_exon_union":[]}))
    cfg=tmp_path/"config.yaml"
    cfg.write_text(yaml.safe_dump({"readouts":{"cage":{"interval":["chr10",12,20],"tracks":{"enformer":[4718]}}}}))
    out=tmp_path/"reduced"
    command=["reduce_profiles.py","--manifest",str(args.manifest),"--associations",str(associations),
        "--profiles",str(args.output),"--observations",str(obs),"--annotation",str(annotation),
        "--config",str(cfg),"--out-dir",str(out)]
    monkeypatch.setattr(sys,"argv",command)
    reduce_profiles.main()
    table=pd.read_csv(out/"member_sums.tsv.gz",sep="\t")
    assert len(table)==2
    np.testing.assert_array_equal(table.reference_sum,[2,2])
    np.testing.assert_array_equal(table.alternate_sum,[2,2])
    audit=json.loads((out/"profiles_audit.json").read_text())
    assert len(audit)==2 and all(len(v["sha256"])==64 for v in audit.values())
    manifest=json.loads(args.manifest.read_text())
    manifest["changed_setting"]=True
    args.manifest.write_text(json.dumps(manifest))
    with pytest.raises(ValueError,match="manifest_sha256"):
        reduce_profiles.main()


def test_preparation_exact_sequence_ids(tmp_path):
    sequence="ACGT"*40
    fasta=tmp_path/"reference.fa"
    fasta.write_text(">chr10\n"+sequence+"\n")
    Path(str(fasta)+".fai").write_text("chr10\t160\t7\t160\t161\n")
    obs=tmp_path/"obs"
    obs.mkdir()
    pd.DataFrame([dict(allele_id="a",edit_id="e",kind="promoter",hg38_start=78,
        hg38_ref=sequence[78:80],hg38_alt="AAAA",anchor_hg38=80)]).to_csv(obs/"variant_effects_alleles.tsv",sep="\t",index=False)
    run={"model":"enformer","study":"ve","input_length":32,"effective_input_length":16,
        "output_bins":8,"output_crop_bp":0,"bin_width":4,"tracks":{"human":[4718]},"selected_tracks":[]}
    runs=tmp_path/"runs.json"
    runs.write_text(json.dumps({"runs":{"ve_enformer":run}}))
    annotation=tmp_path/"annotation.json"
    annotation.write_text(json.dumps({"tss":{"hg38":80}}))
    out=tmp_path/"prepared"
    rows=prepare_inference.build(obs,runs,annotation,fasta,"ve_enformer",out)
    manifest=json.loads((out/"manifest.json").read_text())
    import hashlib
    expected=sequence[64:78]+"AAAA"+sequence[80:94]
    assert rows[0]["alternate_sequence_id"]==hashlib.sha256(expected.encode()).hexdigest()
    assert all(not Path(r["path"]).is_absolute() for r in manifest["sequences"])
