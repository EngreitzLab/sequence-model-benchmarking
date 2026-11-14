"""Reconstruct exact frozen CTCF alleles from reference FASTA and released edits.

Every alternate edit and final 1 Mb sequence must match its released SHA-256.
No RNG is used: the frozen scrub realizations are release inputs.
"""
from __future__ import annotations
import argparse
import hashlib
import sys
from pathlib import Path
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import provenance
from scoring.sequence import IndexedFasta


def sha(sequence):
    return hashlib.sha256(sequence.encode()).hexdigest()


def reconstruct(reference, start, edits, alternates):
    """Apply nonoverlapping reference-coordinate edits, preserving intervening DNA."""
    chunks=[];cursor=int(start)
    for row in edits.sort_values(['reference_start','reference_end'],kind='stable').itertuples(index=False):
        left,right=int(row.reference_start),int(row.reference_end)
        if left<cursor or right<left or right>start+len(reference):
            raise ValueError(f'Overlapping or out-of-bounds edit: {row.edit_id}')
        native=reference[left-start:right-start]
        native_hash=getattr(row,'native_sha256',None)
        if isinstance(native_hash,str) and native_hash and sha(native)!=native_hash:
            raise ValueError(f'Reference edit checksum differs: {row.edit_id}')
        alternate='' if not int(row.alt_length) else alternates[row.alt_sha256]
        if len(alternate)!=int(row.alt_length) or (alternate and sha(alternate)!=row.alt_sha256):
            raise ValueError(f'Alternate edit checksum differs: {row.edit_id}')
        chunks.extend([reference[cursor-start:left-start],alternate]);cursor=right
    chunks.append(reference[cursor-start:])
    return ''.join(chunks)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--construct-dir',type=Path,required=True)
    p.add_argument('--fasta',type=Path,required=True)
    p.add_argument('--out-dir',type=Path,required=True)
    p.add_argument('--sequence-id',action='append',help='Optional subset, for CPU preparation checks')
    a=p.parse_args(argv);d=a.construct_dir;a.out_dir.mkdir(parents=True,exist_ok=True)
    seq=pd.read_csv(d/'sequences.tsv',sep='\t')
    if a.sequence_id:seq=seq.loc[seq.sequence_id.isin(a.sequence_id)].copy()
    if seq.empty:raise ValueError('No selected sequences')
    edits=pd.read_csv(d/'edits.tsv',sep='\t').rename(columns={'reference_start_0based':'reference_start','reference_end_0based':'reference_end'})
    alt=pd.read_csv(d/'alternate_sequences.tsv',sep='\t').set_index('alt_sha256').alternate_sequence.to_dict()
    human='reference_start_0based' in seq
    start_col,end_col=('reference_start_0based','reference_end_0based') if human else ('reference_start','reference_end')
    outfa=a.out_dir/'sequences.fa';checks=[]
    with IndexedFasta(a.fasta) as fasta,outfa.open('w') as handle:
        for row in seq.to_dict('records'):
            start,end=int(row[start_col]),int(row[end_col])
            reference=fasta.fetch(row['chromosome'],start,end)
            sequence=reconstruct(reference,start,edits.loc[edits.sequence_id.eq(row['sequence_id'])],alt)
            if len(sequence)!=int(row['sequence_length']) or sha(sequence)!=row['sequence_sha256']:
                raise ValueError(f"Final sequence checksum differs: {row['sequence_id']}")
            handle.write('>'+row['sequence_id']+'\n')
            for offset in range(0,len(sequence),80):handle.write(sequence[offset:offset+80]+'\n')
            checks.append(dict(sequence_id=row['sequence_id'],sequence_sha256=sha(sequence),length=len(sequence),passed=True))
    seq['fasta_path']=outfa.name;seq['fasta_record']=seq.sequence_id
    manifest=a.out_dir/'sequence_manifest.tsv';seq.to_csv(manifest,sep='\t',index=False)
    regions=pd.read_csv(d/'regions.tsv',sep='\t');regions=regions.loc[regions.sequence_id.isin(seq.sequence_id)]
    if human:
        masks=pd.read_csv(d/'promoter_exon_masks.tsv',sep='\t');masks=masks.loc[masks.sequence_id.isin(seq.sequence_id)].copy()
        masks['region_name']='target_promoter_exon_union'
        regions=pd.concat([regions.loc[~regions.region_name.eq('target_promoter_exon_union')],masks],ignore_index=True)
    regions_path=a.out_dir/'region_manifest.tsv';regions.to_csv(regions_path,sep='\t',index=False)
    check_path=a.out_dir/'sequence_checks.tsv';pd.DataFrame(checks).to_csv(check_path,sep='\t',index=False)
    provenance.write(a.out_dir,step='ctcf_prepare_sequences',inputs={
        'sequences':d/'sequences.tsv','edits':d/'edits.tsv','alternates':d/'alternate_sequences.tsv',
        'regions':d/'regions.tsv','fasta_index':Path(str(a.fasta)+'.fai'),
        **({'promoter_exons':d/'promoter_exon_masks.tsv'} if human else {})},
        outputs={'fasta':outfa,'manifest':manifest,'regions':regions_path,'checks':check_path},
        parameters={'reference_fasta':a.fasta.name,'reference_bytes':a.fasta.stat().st_size,
                    'reference_mtime_ns':a.fasta.stat().st_mtime_ns,'all_sequence_hashes_verified':True},code=[__file__])
    print(f'Reconstructed {len(seq)} exact 1 Mb sequences')

if __name__=='__main__':main()
