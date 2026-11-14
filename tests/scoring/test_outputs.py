"""Resume rejection when model/input identity changes."""
import json
import pytest
from scoring import outputs


def test_checkpoint_refuses_changed_inputs(tmp_path):
    output=tmp_path/'scores.tsv'
    settings={'input_identity':{'pairs_sha256':'a','checkpoint_sha256':'b'}}
    outputs.check_run_settings(output,settings)
    (tmp_path/'scores.tsv.checkpoint.tsv').write_text('x\n1\n')
    outputs.check_run_settings(output,settings)
    with pytest.raises(SystemExit):
        outputs.check_run_settings(output,{'input_identity':{'pairs_sha256':'changed','checkpoint_sha256':'b'}})


def test_expected_weights_checksum_is_verified(tmp_path):
    files={}
    for name in ['pairs','annotation','metadata','fasta','checkpoint']:
        files[name]=tmp_path/name;files[name].write_text(name)
    (tmp_path/'fasta.fai').write_text('index')
    with pytest.raises(ValueError,match='Checkpoint checksum'):
        outputs.input_identity(**files,expected_checkpoint='wrong')
