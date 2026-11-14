"""Reject changed weights before loading an explicit-sequence model."""
import sys
import pandas as pd
import pytest
from scoring import explicit_forward as forward


def test_forward_checksum_guard_precedes_model_load(tmp_path,monkeypatch):
    dna=tmp_path/'dna.fa';dna.write_text('>s\nACGTACGT\n')
    manifest=tmp_path/'manifest.tsv'
    pd.DataFrame([dict(sequence_id='s',fasta_path='dna.fa',fasta_record='s',sequence_length=8,
                       organism='human',organism_index=0)]).to_csv(manifest,sep='\t',index=False)
    regions=tmp_path/'regions.tsv'
    pd.DataFrame([dict(sequence_id='s',region_name='exon',start=0,end=8)]).to_csv(regions,sep='\t',index=False)
    metadata=tmp_path/'metadata.parquet'
    pd.DataFrame([dict(output_type='rna_seq',track_index=0,track_name='RNA',organism='human',
                       assay_title='polyA plus RNA-seq',biosample_name='K562',ontology_curie='EFO:0002067',
                       strand='.',data_source='test',nonzero_mean=1.0)]).to_parquet(metadata)
    model=tmp_path/'weights';model.write_bytes(b'changed weights')
    monkeypatch.setattr(sys,'argv',['explicit_forward.py','--manifest',str(manifest),'--regions',str(regions),
      '--metadata',str(metadata),'--track-config','rna_seq:0','--resolution','1','--model',str(model),
      '--checkpoint-sha256','f'*64,'--output',str(tmp_path/'scores.tsv')])
    def forbidden():raise AssertionError('The model must not load on checksum mismatch')
    monkeypatch.setattr(forward,'require_alphagenome_deps',forbidden)
    with pytest.raises(ValueError,match='checkpoint SHA-256 differs'):forward.main()
