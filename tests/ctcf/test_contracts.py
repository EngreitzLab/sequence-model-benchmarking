"""Scientific coordinate/reduction contracts, plus staged-data comparisons."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from ctcf import ctcf_core as core
from ctcf.prepare_sequences import reconstruct, sha, main as prepare
from ctcf.verify_constructs import expected_strands


def test_contact_difference_ratio_and_expression_are_distinct():
    values={'control':2.,'condition':3.}
    assert core.contact_change(values,'control')['condition']==1
    assert core.enrichment_ratio([1])[0]==pytest.approx(np.e)
    assert core.ratio_to_baseline(values,'control')['condition']==1.5
    with pytest.raises(ValueError):core.ratio_to_baseline({'control':0},'control')


def test_interval_mapping_and_full_overlap_bins():
    edits=pd.DataFrame([dict(edit_id='i',reference_start=20,reference_end=20,delta=5)])
    assert core.map_reference_interval(20,30,10,edits)==(15,25)
    with pytest.raises(ValueError):core.map_reference_interval(19,21,10,edits)
    assert core.overlapped_bins(2047,2049)==(0,2)
    assert core.overlapped_bins(2048,4096)==(1,2)


def test_cassette_directions_are_relative_to_enhancer_side():
    assert expected_strands('P',True)==([1],[1])
    assert expected_strands('E',True)==([-1],[-1])
    assert expected_strands('P',False)==([-1],[-1])
    assert expected_strands('E',False)==([1],[1])
    assert expected_strands('I',False)==([-1],[1])


def test_pool_counts_before_normalization():
    counts=np.array([[2,3,10],[4,1,20]])
    q,b=core.pooled_readouts(counts,.2)
    assert q==pytest.approx((6+.2*4)/30)
    assert b==pytest.approx(10/30)
    frame=pd.DataFrame({'group':['g','g'],'value':[1.,3.]})
    summary=core.summarize_loci(frame,'value',['group']).iloc[0]
    assert summary['mean']==2 and summary['sem']==pytest.approx(1)


def test_reconstruction_requires_native_and_alternate_hashes():
    edits=pd.DataFrame([dict(edit_id='replace',reference_start=12,reference_end=14,
                             native_sha256=sha('GT'),alt_length=2,alt_sha256=sha('AA'))])
    assert reconstruct('ACGTAC',10,edits,{sha('AA'):'AA'})=='ACAAAC'
    with pytest.raises(ValueError):reconstruct('ACGTAC',10,edits,{sha('AA'):'TT'})


def test_promoter_mask_keeps_distinct_region_name(tmp_path):
    d=tmp_path/'release';d.mkdir();out=tmp_path/'prepared'
    fa=tmp_path/'ref.fa';fa.write_text('>chr1\nACGTACGTACGT\n')
    Path(str(fa)+'.fai').write_text('chr1\t12\t6\t12\t13\n')
    pd.DataFrame([dict(sequence_id='s',chromosome='chr1',reference_start_0based=0,
                      reference_end_0based=12,sequence_length=12,sequence_sha256=sha('ACGTACGTACGT'))]).to_csv(d/'sequences.tsv',sep='\t',index=False)
    pd.DataFrame(columns=['sequence_id','edit_id','reference_start','reference_end','alt_length','alt_sha256']).to_csv(d/'edits.tsv',sep='\t',index=False)
    pd.DataFrame(columns=['alt_sha256','alternate_sequence']).to_csv(d/'alternate_sequences.tsv',sep='\t',index=False)
    full=pd.DataFrame([dict(sequence_id='s',region_name='target_exon_union',interval_index=0,start=0,end=12)])
    full.to_csv(d/'regions.tsv',sep='\t',index=False)
    full.assign(start=4,end=8).to_csv(d/'promoter_exon_masks.tsv',sep='\t',index=False)
    prepare(['--construct-dir',str(d),'--fasta',str(fa),'--out-dir',str(out)])
    regions=pd.read_csv(out/'region_manifest.tsv',sep='\t').set_index('region_name')
    assert regions.loc['target_exon_union',['start','end']].tolist()==[0,12]
    assert regions.loc['target_promoter_exon_union',['start','end']].tolist()==[4,8]


@pytest.mark.requires_data
def test_all_staged_contracts_and_frozen_tables(release_dir,tmp_path,results_dir):
    from ctcf.verify_constructs import main as verify
    from ctcf.compare_reference import main as compare
    verify(['--car2-dir',str(release_dir/'ctcf_car2_alphagenome_v1'),
            '--human-dir',str(release_dir/'ctcf_human_alphagenome_v1'),
            '--simulation-dir',str(release_dir/'ctcf_cohesin_simulation_v1'),
            '--out-dir',str(tmp_path/'verification')])
    report=json.loads((tmp_path/'verification/verification.json').read_text())
    assert report['cassettes_checked']==report['cassettes_passed']==252
    assert report['mask_checks']==report['mask_checks_passed']==204
    repo=Path(__file__).resolve().parents[2]
    compare(['--ctcf',str(results_dir/'ctcf'),'--figures',str(repo/'figures'),'--out-dir',str(tmp_path/'comparison')])
    assert json.loads((tmp_path/'comparison/reference_comparison.json').read_text())['passed']
