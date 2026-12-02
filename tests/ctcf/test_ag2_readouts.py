"""Contact-scale and matched-baseline contracts for the AG2 extension."""
import numpy as np
import pandas as pd
import pytest
from ctcf import ctcf_core as core
from ctcf.ag2_readouts import contact_statistics, contacts, normalize_rna, verify_geometry


def test_arithmetic_linear_contact_differs_from_geometric_ratio():
    baseline = np.log([1., 9.]).astype(np.float32)
    condition = np.log([4., 4.]).astype(np.float32)
    ratio = core.linear_enrichment_mean(condition) / core.linear_enrichment_mean(baseline)
    geometric = np.exp(condition.mean() - baseline.mean())
    assert ratio == pytest.approx(.8)
    assert geometric == pytest.approx(4 / 3)
    assert ratio != pytest.approx(geometric)


def test_ag2_linear_pixels_are_not_exponentiated():
    log_mean, linear_mean = contact_statistics([1., 9.])
    assert linear_mean == 5
    assert np.exp(log_mean) == pytest.approx(3)
    for invalid in [[0., 1.], [-1., 1.], [np.nan]]:
        with pytest.raises(ValueError):
            contact_statistics(invalid)


def test_car2_geometric_and_human_arithmetic_use_same_linear_pixels():
    frame = pd.DataFrame(dict(sequence_id=["base", "edit"], architecture=["baseline", "P"],
                              baseline_sequence_id=["base", "base"]))
    pixels = pd.DataFrame(dict(sequence_id=["base", "base", "edit", "edit"],
                               row_bin=[0, 0, 0, 0], column_bin=[0, 1, 0, 1],
                               value=[1., 9., 4., 4.], bin_width_bp=2048, scale="linear_OE"))
    human = contacts(pixels.assign(run="ten_loci", condition="k562"), frame, "ten_loci", "k562")
    car2 = contacts(pixels.assign(run="car2", condition="es_e14"), frame, "car2", "es_e14")
    assert human.plot_value.tolist() == pytest.approx([1., .8])
    assert car2.plot_value.tolist() == pytest.approx([1., 4/3])
    assert car2.contact_biosample.eq("ES-E14 (imputed)").all()


def test_configured_human_strand_track_is_required():
    raw = pd.DataFrame(dict(sequence_id=["locus__native", "locus__native_P"],
                            locus_id="locus", gene_strand="+", condition=["native", "native_P"],
                            imputation_mode="observed", head="rna_seq", resolution=1,
                            track_index=119, score_sum=[2., 3.]))
    cfg = {"human": {"rna": {"tracks_by_strand": {"+": 119, "-": 390}}}}
    assert normalize_rna(raw, human=True, cfg=cfg).plot_value.tolist() == [1., 1.5]
    cfg["human"]["rna"]["tracks_by_strand"]["+"] = 390
    with pytest.raises(ValueError, match="strand matched"):
        normalize_rna(raw, human=True, cfg=cfg)


def test_contact_pixels_require_all_overlapped_bins():
    regions = pd.DataFrame(dict(sequence_id=["s", "s"], region_name=["E", "P"],
                                start=[0, 2047], end=[2048, 2049]))
    seq = pd.DataFrame(dict(sequence_id=["s"], sequence_sha256=["hash"]))
    pixels = pd.DataFrame(dict(run="car2", condition="es_e14", sequence_id="s",
                               row_bin=[0, 0], column_bin=[0, 1]))
    verify_geometry(pixels, regions, seq, "car2", ["E", "P"])
    with pytest.raises(ValueError, match="interval overlap"):
        verify_geometry(pixels.iloc[:1], regions, seq, "car2", ["E", "P"])
