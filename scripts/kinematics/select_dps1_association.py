#!/usr/bin/env python3
"""Audit DPS1 candidates and split nominal selected rows by verified GEN sources."""

import argparse
from array import array
from collections import Counter
import csv
from dataclasses import dataclass
import json
import math
from pathlib import Path
from types import SimpleNamespace

import awkward as ak
import uproot

from scripts.kinematics.merge_apply_cuts import (
    ROOT, TREE_NAME, apply_snapshot_casts, configure_rdf, prepare_snapshot_metadata,
)
from ntuple_analyzer.pipeline_common import build_root_string_vector, declare_rdf_helpers, get_dataset_schema

B_FIELDS = ("MC_nSubprocesses", "MC_GenPart_subprocessIdx", "MC_GenPart_subprocessQuality")
A_FIELD = "MC_GenPart_subprocessIdxByOrder"
EVENT_KEY = ("runNum", "lumiNum", "evtNum")
MUON_PAIRS = tuple(tuple(f"Jpsi_{j}_mu_{k}_Idx" for k in (1, 2)) for j in (1, 2))
KAON_PAIR = ("Phi_K_1_genMatchIdx", "Phi_K_2_genMatchIdx")
MATCH_FIELDS = (
    "MC_GenPart_pdgId", "MC_GenPart_motherGenIdx", "muGenMatchIdx",
    *MUON_PAIRS[0], *MUON_PAIRS[1], *KAON_PAIR, "Jpsi_1_pt", "Jpsi_2_pt",
)
MOTHER_NAMES = ("lead", "sublead", "phi")
CLASS_CODES = {"unknown": 0, "DPS1_L": 1, "DPS1_S": 2}
STAGES = ("candidate", "both_muon_pairs", "also_kaon_pair", "resolved_B")


@dataclass(frozen=True)
class Association:
    label: str = "unknown"
    reason: str = ""
    stage: int = 0
    mothers: tuple = (-1, -1, -1)
    quality: tuple = (-1, -1, -1)
    origin: tuple = (-1, -1, -1)
    order_label: str = "unknown"


def index(value, size):
    if isinstance(value, (float, int)) and math.isfinite(value) and 0 <= value < size:
        if value == int(value):
            return int(value)
    return -1


def at(values, position):
    return values[position] if 0 <= position < len(values) else -1


def decay_parent(child, pdg, parents, expected):
    """Follow exact-PDG daughter copies and return the actual decay mother."""
    if child < 0:
        return -1
    daughter = pdg[child]
    seen = {child}
    while True:
        parent = index(at(parents, child), len(pdg))
        if parent < 0 or parent in seen:
            return -1
        if pdg[parent] != daughter:
            return parent if pdg[parent] == expected else -1
        seen.add(parent)
        child = parent


def match_pair(matches, pdg, parents, daughter, mother):
    children = [index(match, len(pdg)) for match in matches]
    if -1 in children or sorted(pdg[i] for i in children) != [-daughter, daughter]:
        return -1
    a, b = (decay_parent(i, pdg, parents, mother) for i in children)
    return a if a == b else -1


def labels_for_origin(origins, n):
    lead, sublead, phi = (index(value, n) for value in origins)
    if -1 in (lead, sublead, phi):
        return "unknown", "missing_origin"
    if lead == sublead:
        return "unknown", "same_jpsi_origin"
    return ("DPS1_L" if phi == lead else "DPS1_S"), ""


def event_schema(event, file_schema):
    if file_schema != "ok":
        return file_schema
    n, origins, qualities = (event[name] for name in B_FIELDS)
    if len(origins) != len(event[MATCH_FIELDS[0]]) or len(qualities) != len(origins):
        return "invalid_schema"
    for origin, quality in zip(origins, qualities):
        if quality not in range(6) or (index(origin, n) >= 0) != (quality == 1):
            return "invalid_schema"
        if quality != 1 and origin != -1:
            return "invalid_schema"
    return "ok"


def classify(event, candidate, status):
    if status != "ok":
        return Association(reason=status)
    pdg, parents, mu_matches = (event[name] for name in MATCH_FIELDS[:3])
    if len(parents) != len(pdg):
        return Association(reason="invalid_schema")
    mothers = []
    for pair in MUON_PAIRS:
        muons = (index(at(event[name], candidate), len(mu_matches)) for name in pair)
        mothers.append(match_pair([at(mu_matches, mu) for mu in muons], pdg, parents, 13, 443))
    if -1 in mothers:
        return Association(reason="unmatched_muons")
    if mothers[0] == mothers[1]:
        return Association(reason="same_jpsi_mother", stage=1)
    kaons = [at(event[name], candidate) for name in KAON_PAIR]
    phi = match_pair(kaons, pdg, parents, 321, 333)
    if phi < 0:
        return Association(reason="unmatched_kaons", stage=1)
    pt1, pt2 = (at(event[name], candidate) for name in ("Jpsi_1_pt", "Jpsi_2_pt"))
    if not all(math.isfinite(pt) and pt >= 0 for pt in (pt1, pt2)):
        return Association(reason="invalid_reco_pt", stage=2)
    if pt1 == pt2:
        return Association(reason="reco_tie", stage=2)
    if pt1 < pt2:
        mothers.reverse()
    mothers = (*mothers, phi)
    n, origins, qualities = (event[name] for name in B_FIELDS)
    quality = tuple(qualities[i] for i in mothers)
    origin = tuple(origins[i] for i in mothers)
    order = event.get(A_FIELD, ())
    order_label = "unknown"
    if n == 2 and len(order) == len(pdg):
        order_label, _ = labels_for_origin((order[i] for i in mothers), n)
    if n != 2:
        label, reason = "unknown", "invalid_structure"
    elif any(value != 1 for value in quality):
        label, reason = "unknown", "missing_origin"
    else:
        label, reason = labels_for_origin(origin, n)
    return Association(label, reason, 2 if reason else 3, mothers, quality, origin, order_label)


def audit_file(source, writer):
    selected_lookup = {}
    counters = Counter()
    events = [set() for _ in STAGES]
    seen_events = set()
    options = {"timeout": 30}
    if source.startswith("root://"):
        options["handler"] = uproot.source.xrootd.XRootDSource
    elif "://" not in source:
        options["handler"] = uproot.source.file.MultithreadedFileSource
    with uproot.open(source, **options) as root_file:
        tree_name = TREE_NAME if TREE_NAME in root_file else "X_data"
        tree = root_file[tree_name]
        branches = set(tree.keys())
        formal = branches.intersection(B_FIELDS)
        file_schema = "schema_missing" if not formal else "ok"
        if formal and (len(formal) != len(B_FIELDS) or not set(MATCH_FIELDS) <= branches):
            file_schema = "invalid_schema"
        if file_schema == "ok":
            expected_types = ("int32_t", "std::vector<int32_t>", "std::vector<int32_t>")
            if tuple(tree[name].typename for name in B_FIELDS) != expected_types:
                file_schema = "invalid_schema"
        fields = [*EVENT_KEY, "Pri_mass"]
        if file_schema == "ok":
            fields += [*B_FIELDS, *MATCH_FIELDS]
            if A_FIELD in branches:
                fields.append(A_FIELD)
        for rows, report in tree.iterate(fields, step_size="32 MB", report=True):
            for entry, event in enumerate(ak.to_list(rows), report.tree_entry_start):
                event_key = tuple(event[name] for name in EVENT_KEY)
                if event_key in seen_events:
                    raise ValueError(f"Duplicate event key in {source}: {event_key}")
                seen_events.add(event_key)
                status = event_schema(event, file_schema)
                counters[f"events_{status}"] += 1
                records = []
                for candidate in range(len(event["Pri_mass"])):
                    record = classify(event, candidate, status)
                    records.append(record)
                    row = [source, entry, *event_key, candidate, record.label, record.reason,
                           *record.mothers, *record.quality, *record.origin, record.order_label]
                    writer.writerow(row)
                    counters[record.reason or record.label] += 1
                    if record.reason == "invalid_schema":
                        counters["invalid_schema_candidates"] += 1
                    if record.label != "unknown" and record.order_label != "unknown":
                        counters["A_B_both_resolved"] += 1
                        counters["A_B_agree"] += record.label == record.order_label
                    for level in range(record.stage + 1):
                        counters[STAGES[level]] += 1
                        events[level].add(entry)
                if records:
                    selected_lookup[entry] = (event_key, records)
    if counters["events_invalid_schema"] or counters["invalid_schema_candidates"]:
        file_schema = "invalid_schema"
    return selected_lookup, dict(tree=tree_name, schema=file_schema, entries=len(seen_events),
                                 counts=dict(counters),
                                 event_counts=dict(zip(STAGES, map(len, events))))


def select_file(source, tree_name, ordinal, output, lookup, writer):
    schema = get_dataset_schema("JJP", "mc")
    columns, casts = prepare_snapshot_metadata(source, schema, tree_name=tree_name)
    frame = configure_rdf(schema, [source], SimpleNamespace(max_events=0, muon_id="soft"),
                          raw_entry_column="dps1_raw_entry", tree_name=tree_name)
    frame = apply_snapshot_casts(frame, casts)
    nominal = output / f".nominal_{ordinal:05d}.root"
    frame.Snapshot("selected", str(nominal), build_root_string_vector([*columns, "dps1_raw_entry"]))

    counts = Counter()
    with ROOT.TFile.Open(str(nominal)) as original:
        tree = original.Get("selected")
        if not tree:
            raise ValueError(f"Missing selected tree in {nominal}")
        outputs = {}
        code = array("i", [0])
        candidate_number = array("i", [0])
        raw_source = ROOT.std.string(source)
        try:
            for selected_entry, event in enumerate(tree):
                entry, candidate = int(event.dps1_raw_entry), int(event.bestCandIdx)
                event_key, records = lookup[entry]
                if event_key != tuple(getattr(event, name) for name in EVENT_KEY):
                    raise ValueError(f"Raw and selected event keys differ in {source}, entry {entry}")
                if not 0 <= candidate < len(records):
                    raise ValueError(f"Selected candidate outside raw candidate array in {source}, entry {entry}")
                record = records[candidate]
                label = record.label
                if label not in outputs:
                    path = output / label / f"source_{ordinal:05d}.root"
                    target = ROOT.TFile.Open(str(path), "CREATE")
                    if not target or target.IsZombie():
                        raise RuntimeError(f"Cannot create {path}")
                    target.cd()
                    skim = tree.CloneTree(0)
                    skim.Branch("dps1_association", code, "dps1_association/I")
                    skim.Branch("dps1_raw_candidate", candidate_number, "dps1_raw_candidate/I")
                    skim.Branch("dps1_raw_file", raw_source)
                    outputs[label] = target, skim, path
                target, skim, path = outputs[label]
                code[0] = CLASS_CODES[label]
                candidate_number[0] = candidate
                if skim.Fill() < 0:
                    raise RuntimeError(f"Cannot fill {path}")
                writer.writerow([source, entry, *event_key, candidate, selected_entry,
                                 str(path.relative_to(output)), counts[label], candidate,
                                 label, record.reason, *record.mothers, *record.quality, *record.origin])
                counts[label] += 1
        finally:
            for target, skim, _ in outputs.values():
                target.cd()
                skim.Write()
                target.Close()
    nominal.unlink()
    return dict(counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path, help="One DPS1 raw ROOT path or URL per line")
    parser.add_argument("--output-dir", required=True, type=Path, help="Fresh directory for the audit and ROOT skims")
    parser.add_argument("--audit-only", action="store_true")
    args = parser.parse_args()
    sources = [line.strip() for line in args.inputs.read_text().splitlines() if line.strip()]
    if not sources or len(set(sources)) != len(sources):
        parser.error("Need a nonempty list of distinct DPS1 raw ROOT files")
    output = args.output_dir
    output.mkdir(parents=True)
    if not args.audit_only:
        if ROOT.IsImplicitMTEnabled():
            ROOT.DisableImplicitMT()
        declare_rdf_helpers()
        for label in CLASS_CODES:
            (output / label).mkdir()
    key = ["raw_file", "raw_entry", *EVENT_KEY, "candidate"]
    mother_fields = [*(f"{name}_genIdx" for name in MOTHER_NAMES),
                     *(f"B_quality_{name}" for name in MOTHER_NAMES),
                     *(f"B_origin_{name}" for name in MOTHER_NAMES)]
    files = []
    selected_counts = Counter()
    with (output / "raw_candidates.csv").open("w", newline="") as raw, \
         (output / "selected_candidates.csv").open("w", newline="") as selected:
        raw_writer, selected_writer = csv.writer(raw), csv.writer(selected)
        raw_writer.writerow([*key, "B", "B_reason", *mother_fields, "A"])
        selected_writer.writerow([*key, "nominal_selected_entry", "selected_file", "selected_entry",
                                  "selected_candidate", "B", "B_reason", *mother_fields])
        for ordinal, source in enumerate(sources):
            lookup, summary = audit_file(source, raw_writer)
            summary["file"] = source
            if not args.audit_only:
                summary["selected"] = select_file(source, summary["tree"], ordinal, output, lookup, selected_writer)
                selected_counts.update(summary["selected"])
            files.append(summary)
    (output / "summary.json").write_text(json.dumps(
        dict(files=files, selected=dict(selected_counts), codes=CLASS_CODES, audit_only=args.audit_only),
        indent=2) + "\n")


if __name__ == "__main__":
    main()
