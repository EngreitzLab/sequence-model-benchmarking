"""Compare recomputed CTCF readouts with frozen publication tables."""
from __future__ import annotations
import argparse
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import provenance


def compare(new, old, keys, columns):
    joined=new.merge(old,on=keys,suffixes=('_new','_old'),how='outer',indicator=True,validate='one_to_one')
    if not joined['_merge'].eq('both').all():raise ValueError(f'Row keys differ: {keys}')
    differences={c:float(np.nanmax(np.abs(joined[c+'_new']-joined[c+'_old']))) for c in columns}
    for column in columns:
        np.testing.assert_allclose(joined[column+'_new'],joined[column+'_old'],rtol=1e-12,atol=1e-12,equal_nan=True)
    return {'rows':len(joined),'maximum_absolute_difference':differences}


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ctcf',type=Path,required=True);p.add_argument('--figures',type=Path,required=True)
    p.add_argument('--out-dir',type=Path,required=True);a=p.parse_args(argv)
    a.out_dir.mkdir(parents=True,exist_ok=True);read=lambda path:pd.read_csv(path,sep='\t');f=a.figures
    pairs=[('2k',a.ctcf/'car2/expression.tsv', f/'figure_2/source_data/2k_reference.tsv',['series','architecture'],['plot_value']),('2m',a.ctcf/'human/rna_summary.tsv', f/'figure_2/source_data/2m_reference.tsv',['series','architecture'],['mean','sem']),('2n',a.ctcf/'human/contact_summary.tsv', f/'figure_2/source_data/2n_reference.tsv',['series','architecture'],['mean','sem']),('s4b_rna',a.ctcf/'human/rna_per_locus.tsv', f/'supplementary/figure_s4/source_data/s4b_rna_reference.tsv',['background','locus_id','architecture'],['plot_value']),('s4b_simulation',a.ctcf/'simulation/human_selected.tsv', f/'supplementary/figure_s4/source_data/s4b_simulation_reference.tsv',['locus_id','architecture'],['Q_fc','B_fc','Q_low','Q_high','B_low','B_high'])]
    report={};inputs={}
    ref=f/'supplementary/figure_s4/source_data/s4a_profiles_reference.npz'
    with np.load(a.ctcf/'car2_chip/difference_profiles.npz') as new, np.load(ref) as old:
        for key in ['values','raw_values','aligned_values']:
            np.testing.assert_array_equal(new[key],old[key])
        np.testing.assert_array_equal(new['edges_kb'],old['edges_kb'][0])
    report['s4a']={'profiles':8,'bins_per_profile':8192,'exact':True}
    inputs['s4a_profiles']=ref
    inputs['s4a_recomputed']=a.ctcf/'car2_chip/difference_profiles.npz'
    for name,new_path,old_path,keys,columns in pairs:
        new,old=read(new_path),read(old_path)
        if name=='2k':
            old=old.loc[old.series.ne('Simulation')].copy();old['series']=old.series.replace({'Földes':'Observed'})
        if name=='s4b_simulation':
            old=old.loc[old.capture_probability.eq(.9)].copy();old.architecture=old.architecture.str.replace('_','+',regex=False)
        report[name]=compare(new,old,keys,columns);inputs[name+'_new']=new_path;inputs[name+'_reference']=old_path
    car2_sim=read(a.ctcf/'simulation/car2_selected.tsv')
    reference=read(f/'figure_2/source_data/2k_reference.tsv')
    report['2k_simulation']=compare(car2_sim,reference.loc[reference.series.eq('Simulation')],['architecture'],['Q_fc','Q_low','Q_high'])
    inputs['car2_simulation']=a.ctcf/'simulation/car2_selected.tsv'
    old_contact=read(f/'figure_2/source_data/2l_reference.tsv')
    sim_contact=car2_sim.rename(columns={'B_fc':'plot_value','B_low':'low','B_high':'high'})
    report['2l_simulation']=compare(sim_contact,old_contact.loc[old_contact.series.eq('Simulation')],['architecture'],['plot_value','low','high'])
    new=read(a.ctcf/'car2/contact.tsv').rename(columns={'enrichment_ratio':'plot_value'});old=read(f/'figure_2/source_data/2l_reference.tsv')
    report['2l']=compare(new,old.loc[old.series.eq('AlphaGenome')],['architecture'],['plot_value'])
    inputs['2l_new']=a.ctcf/'car2/contact.tsv';inputs['2l_reference']=f/'figure_2/source_data/2l_reference.tsv'
    new=read(a.ctcf/'human/contact_per_locus.tsv').rename(columns={'plot_value':'source_delta_log_enrichment','enrichment_ratio':'plot_value'});old=read(f/'supplementary/figure_s4/source_data/s4b_contact_reference.tsv')
    report['s4b_contact']=compare(new,old,['background','locus_id','architecture'],['plot_value','source_delta_log_enrichment'])
    inputs['s4_contact_new']=a.ctcf/'human/contact_per_locus.tsv';inputs['s4_contact_reference']=f/'supplementary/figure_s4/source_data/s4b_contact_reference.tsv'
    output=a.out_dir/'reference_comparison.json';output.write_text(json.dumps({'passed':True,'comparisons':report},indent=2)+'\n')
    provenance.write(a.out_dir,step='ctcf_compare_reference',inputs=inputs,outputs={'comparison':output},code=[__file__]);print(output.read_text())

if __name__=='__main__':main()
