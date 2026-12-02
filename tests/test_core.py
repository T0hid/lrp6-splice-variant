"""Unit tests for the pipeline logic. Run: python -m pytest -q"""

import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from lrp6vs.protein import ProteinInfo, glyco_change, sequon_positions  # noqa: E402
from lrp6vs.structure import map_chain_to_uniprot, partner_category  # noqa: E402
from lrp6vs.utils import parse_protein_change  # noqa: E402
from lrp6vs.variants import aggregate_clinvar, disease_groups  # noqa: E402


# ---------------------------------------------------------------- parsing

@pytest.mark.parametrize("text,expected", [
    ("p.Arg611Cys", ("R", 611, "C")),
    ("NM_002336.3(LRP6):c.1831C>T (p.Arg611Cys)", ("R", 611, "C")),
    ("R611C", ("R", 611, "C")),
    ("p.Pro97=", None),
    ("p.Arg611Ter", None),
    ("p.Arg611Arg", None),
    ("", None),
    (None, None),
])
def test_parse_protein_change(text, expected):
    assert parse_protein_change(text) == expected


def test_disease_groups():
    kw = {"TA": ["tooth"], "CVD": ["coronary"]}
    assert disease_groups(["Tooth agenesis, selective, 7"], kw) == {"TA"}
    assert disease_groups(["not provided", "Inborn genetic diseases"], kw) == set()
    assert disease_groups(["Coronary artery disease", "Tooth agenesis"], kw) == {"TA", "CVD"}
    assert disease_groups(["Keratoconus"], kw) == {"OTHER"}
    assert disease_groups(["LRP6-related disorder"], kw) == set()


def test_aggregate_clinvar_conflict_and_stars():
    rec = pd.DataFrame([
        {"variant": "R1C", "class_group": "P/LP", "stars": 1, "accession": "A", "traits": "x", "disease": "TA"},
        {"variant": "R1C", "class_group": "B/LB", "stars": 0, "accession": "B", "traits": "y", "disease": ""},
        {"variant": "G2V", "class_group": "VUS", "stars": 1, "accession": "C", "traits": "z", "disease": "CVD"},
    ])
    out = aggregate_clinvar(rec, min_stars=1).set_index("variant")
    assert out.loc["R1C", "clinvar_class"] == "conflicting"        # all records
    assert out.loc["R1C", "clinvar_label_class"] == "P/LP"         # only >= 1 star
    assert out.loc["G2V", "clinvar_disease"] == "CVD"


# ---------------------------------------------------------------- protein

def test_glycosylation_motifs():
    seq = "AANGSAAAAA"            # N3 in N-G-S motif
    info = ProteinInfo("X", seq, glyco_sites={3}, extracellular=(1, 10))
    assert sequon_positions(seq) == {3}
    assert glyco_change(info, 5, "A") == (1, 0)    # S5A removes the motif
    assert glyco_change(info, 4, "P") == (1, 0)    # N-P-S is not a motif
    assert glyco_change(info, 7, "N")[1] == 0      # N7-A-A: no S/T at +2
    assert glyco_change(info, 8, "N")[1] == 0
    info2 = ProteinInfo("X", "AAAAAAASAA", extracellular=(1, 10))
    assert glyco_change(info2, 6, "N") == (0, 1)   # creates N6-A7-S8


# ---------------------------------------------------------------- structure

def test_chain_mapping_and_partners():
    uni = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ"
    chain = uni[10:40]
    mapping = map_chain_to_uniprot(chain, uni)
    assert mapping[0] == 11 and mapping[29] == 40
    assert map_chain_to_uniprot("WWWWWWWWWWWW", uni) is None
    assert partner_category("Dickkopf-related protein 1") == "DKK"
    assert partner_category("Protein Wnt-3a") == "WNT"
    assert partner_category("Phosphorylated Wnt receptor LRP6 c-motif") == "LRP6"
    assert partner_category("YW210.09 Fab heavy chain") == "BINDER"
    assert partner_category("Sclerostin") == "SOST"
