from copy import deepcopy

import pytest

from scripts.kinematics.select_dps1_association import (
    A_FIELD, B_FIELDS, classify, event_schema,
)


@pytest.fixture
def event():
    # Two J/psi, two phi, and a same-PDG copy above a matched muon.
    return {
        "MC_GenPart_pdgId": [443, 443, 333, 333, 13, -13, 13, -13, 321, -321, 321, -321, 13],
        "MC_GenPart_motherGenIdx": [-1, -1, -1, -1, 12, 0, 1, 1, 2, 2, 3, 3, 0],
        "muGenMatchIdx": [4, 5, 6, 7],
        "Jpsi_1_mu_1_Idx": [0.0, 0.0], "Jpsi_1_mu_2_Idx": [1, 1],
        "Jpsi_2_mu_1_Idx": [2, 2], "Jpsi_2_mu_2_Idx": [3, 3],
        "Phi_K_1_genMatchIdx": [8, 10], "Phi_K_2_genMatchIdx": [9, 11],
        "Jpsi_1_pt": [9.0, 9.0], "Jpsi_2_pt": [7.0, 7.0],
        B_FIELDS[0]: 2, B_FIELDS[1]: [0, 1, 0, 1] + [-1]*9,
        B_FIELDS[2]: [1, 1, 1, 1] + [0]*9,
        A_FIELD: [1, 0, 1, 0] + [-1]*9,
    }


def test_two_phi_and_reco_order(event):
    assert event_schema(event, "ok") == "ok"
    assert classify(event, 0, "ok").label == "DPS1_L"
    assert classify(event, 1, "ok").label == "DPS1_S"
    assert classify(event, 1, "ok").order_label == "DPS1_S"
    del event[A_FIELD]
    event["Jpsi_2_pt"][0] = 10
    swapped = classify(event, 0, "ok")
    assert swapped.mothers == (1, 0, 2)
    assert swapped.label == "DPS1_S"
    event["Jpsi_2_pt"][0] = 9
    assert classify(event, 0, "ok").reason == "reco_tie"


@pytest.mark.parametrize("bad", [-1, 500, .5, float("nan")])
def test_invalid_index(event, bad):
    event["Jpsi_1_mu_1_Idx"][0] = bad
    assert classify(event, 0, "ok").reason == "unmatched_muons"


def test_unknown_and_file_schema(event):
    assert classify(event, 0, "schema_missing").reason == "schema_missing"
    bad = deepcopy(event)
    bad[B_FIELDS[2]].pop()
    assert event_schema(bad, "ok") == "invalid_schema"
    bad = deepcopy(event)
    bad[B_FIELDS[2]][2] = 2
    assert event_schema(bad, "ok") == "invalid_schema"
    bad[B_FIELDS[1]][2] = -1
    assert event_schema(bad, "ok") == "ok"
    result = classify(bad, 0, "ok")
    assert (result.reason, result.label, result.order_label) == ("missing_origin", "unknown", "DPS1_L")
    event[B_FIELDS[1]][1] = 0
    assert classify(event, 0, "ok").reason == "same_jpsi_origin"


def test_copy_cycle_and_wrong_charge(event):
    event["MC_GenPart_motherGenIdx"][12] = 4
    assert classify(event, 0, "ok").reason == "unmatched_muons"
    event["MC_GenPart_motherGenIdx"][12] = 0
    event["MC_GenPart_pdgId"][9] = 321
    assert classify(event, 0, "ok").reason == "unmatched_kaons"
