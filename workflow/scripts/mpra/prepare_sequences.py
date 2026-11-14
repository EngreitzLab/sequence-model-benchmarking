#!/usr/bin/env python3
"""Rebuild MPRA model inputs from released sequences and frozen genomic designs.

Reporter inputs cover full constructs used in the manuscript parameter fits.
Endogenous inputs restore each focal enhancer against three matched shuffled
backgrounds. --check-only verifies hashes without writing the large FASTAs.
--max-pairs limits CPU checks; it does not change flanks, masks or seeds.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import provenance
from scoring.explicit_sequences import IndexedFasta, reverse_complement
import constructs


def digest(sequence):
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def overlap(a, b):
    return a[0] < b[1] and b[0] < a[1]


def shuffle_block(sequence, seed):
    """Original end_cont_presp2 Eulerian shuffle, preserving Ns and endpoints."""
    rng = random.Random(seed)

    def shuffle(match):
        seq = match.group()
        if len(seq) < 3:
            return seq
        edges = defaultdict(list)
        for a, b in zip(seq, seq[1:]):
            edges[a].append(b)
        for values in edges.values():
            rng.shuffle(values)
        stack, path = [seq[0]], []
        while stack:
            if edges[stack[-1]]:
                stack.append(edges[stack[-1]].pop())
            else:
                path.append(stack.pop())
        return "".join(reversed(path))

    alt = re.sub("[ACGT]+", shuffle, sequence)
    assert alt[:1] == sequence[:1] and alt[-1:] == sequence[-1:]
    assert Counter(zip(alt, alt[1:])) == Counter(zip(sequence, sequence[1:]))
    return alt


class Writer:
    def __init__(self, out, check_only, shards):
        self.out, self.check_only, self.shards = out, check_only, shards
        out.mkdir(parents=True, exist_ok=True)
        self.manifest, self.regions, self.seen = [], [], {}
        self.handles = {}

    def register(self, sid, dna, intervals, region, **metadata):
        sha = digest(dna)
        key = (sha, tuple(map(tuple, intervals)))
        if sid in self.seen:
            assert self.seen[sid] == key, f"Conflicting DNA or readout for {sid}"
            return
        self.seen[sid] = key
        shard = len(self.manifest) % self.shards
        name = f"sequences_{shard:02d}.fa"
        if not self.check_only:
            if shard not in self.handles:
                self.handles[shard] = (self.out / name).open("w", buffering=4 * 1024**2)
            self.handles[shard].write(f">{sid}\n{dna}\n")
        self.manifest.append(dict(sequence_id=sid, fasta_path=name, fasta_record=sid,
                                  sequence_length=len(dna), organism_index=0, organism="human",
                                  sequence_sha256=sha, shard=shard, **metadata))
        self.regions.extend(dict(sequence_id=sid, region_name=region, interval_index=i,
                                 start=int(a), end=int(b), basis="frozen_design_rebuilt", shard=shard)
                            for i, (a, b) in enumerate(intervals))

    def close(self):
        for handle in self.handles.values():
            handle.close()
        manifest, regions = pd.DataFrame(self.manifest), pd.DataFrame(self.regions)
        if manifest.empty:
            raise ValueError("No sequences selected")
        manifest.to_csv(self.out / "sequence_manifest.tsv", sep="\t", index=False)
        regions.drop(columns="shard").to_csv(self.out / "region_manifest.tsv", sep="\t", index=False)
        for shard in sorted(manifest.shard.unique()):
            manifest.loc[manifest.shard.eq(shard)].to_csv(self.out / f"sequence_manifest_{shard:02d}.tsv", sep="\t", index=False)
            regions.loc[regions.shard.eq(shard)].drop(columns="shard").to_csv(
                self.out / f"region_manifest_{shard:02d}.tsv", sep="\t", index=False)


def reporter(args, writer):
    d = args.constructs_dir
    paths = {"inserts": d / "inserts.tsv.gz", "geometry": d / "geometry.json",
             "template": d / "construct_template.gb", "flanks": d / "flanks.fa",
             "archived_constructs": d / "construct_manifest.parquet", "pairs": args.pairs}
    geometry = json.loads(paths["geometry"].read_text())
    flanks = constructs.read_flanks(paths["flanks"])
    for side in ("left", "right"):
        assert digest(flanks[f"{side}_flank"]) == geometry[f"{side}_flank_sha256"]
    template = constructs.template_sequence(paths["template"])
    pairs = pd.read_csv(args.pairs, sep="\t", dtype={"promoter_id": str, "enhancer_id": str})
    if args.max_pairs:
        pairs = pairs.head(args.max_pairs)
    inserts = pd.read_csv(paths["inserts"], sep="\t", dtype={"insert_id": str})
    lookup = {(r.library, r.role, r.insert_id): r.sequence for r in inserts.itertuples()}
    frozen = pd.read_parquet(paths["archived_constructs"])
    frozen = frozen.loc[frozen.construct_condition.eq("full_construct")].set_index("pair_uid")
    for row in pairs.itertuples():
        enhancer = lookup[(row.library, "enhancer", row.enhancer_id)]
        promoter = lookup[(row.library, "promoter", row.promoter_id)]
        dna = constructs.assemble(template, enhancer, promoter, geometry["barcode_seq"])
        assert digest(dna) == frozen.at[row.pair_uid, "construct_sha256"]
        shift = len(enhancer) - 264 + len(promoter) - 264
        assert shift == frozen.at[row.pair_uid, "total_shift"]
        offset, length = geometry["construct_offset"], geometry["sequence_length"]
        model = constructs.model_sequence(dna, flanks, offset, length)
        intervals = [(offset + 2541 + shift, offset + 2601 + shift),
                     (offset + 2734 + shift, offset + 2878 + shift)]
        writer.register("reporter_" + digest(row.pair_uid)[:24], model, intervals,
                        "reporter_exon_union_with_barcode", pair_uid=row.pair_uid,
                        library=row.library, construct_condition="full_construct",
                        construct_within_model_window=True, model_sequence_length=length,
                        condition="full_construct")
    return paths, {"pairs": len(pairs), "construct_hash_matches": len(pairs),
                   "conditions": ["full_construct"], "offset": offset, "sequence_length": length}


def endogenous(args, writer):
    d = args.ingenome_dir
    paths = {"inventory": d / "pair_inventory.tsv.gz", "links": d / "pair_replicates.tsv.gz",
             "hosts": d / "hosts.tsv", "blocks": d / "shuffle_blocks.tsv.gz",
             "archived_scores": d / "sequence_scores.tsv.gz",
             "inserts": args.constructs_dir / "inserts.tsv.gz"}
    paths["reference_index"] = Path(str(args.fasta) + ".fai")
    inventory = pd.read_csv(paths["inventory"], sep="\t", dtype={"promoter_id": str})
    links = pd.read_csv(paths["links"], sep="\t", dtype={"promoter_id": str})
    if args.max_pairs:
        ids = inventory.loc[inventory.pair_uid.isin(links.pair_uid), "pair_uid"].head(args.max_pairs)
        links = links.loc[links.pair_uid.isin(ids)]
    pairs = inventory.loc[inventory.pair_uid.isin(links.pair_uid)].set_index("pair_uid")
    hosts = pd.read_csv(paths["hosts"], sep="\t").set_index("host_id")
    blocks = pd.read_csv(paths["blocks"], sep="\t", dtype={"seed": str})
    scores = pd.read_csv(paths["archived_scores"], sep="\t").set_index("sequence_id")
    inserts = pd.read_csv(paths["inserts"], sep="\t", dtype={"insert_id": str})
    lookup = {(r.library, r.insert_id): r.sequence for r in inserts.loc[inserts.role.eq("promoter")].itertuples()}
    cache, matched = {}, 0
    with IndexedFasta(args.fasta) as fasta:
        for (host_id, promoter_id), group in links.groupby(["host_id", "promoter_id"], sort=False):
            row = pairs.loc[group.pair_uid.iloc[0]]
            host = hosts.loc[host_id]
            ws, we = int(host.window_start), int(host.window_end)
            if host_id not in cache:
                cache[host_id] = fasta.fetch(host.chromosome, ws, we)
            native = cache[host_id]
            donor = lookup[(row.library, promoter_id)]
            assert digest(donor) == row.promoter_sequence_sha256
            length, offset, tss = len(donor), int(row.promoter_tss_offset), int(row.host_tss)
            assert length == int(row.promoter_length)
            start = tss - (offset if row.host_strand == "+" else length - offset)
            fp = (start, start + length)
            insert = donor if row.host_strand == "+" else reverse_complement(donor)
            dna = native[:start-ws] + insert + native[start+length-ws:]
            exons = [(a-ws, b-ws) for a, b in json.loads(host.exons)]
            assert len(dna) == 1048576
            for replicate, replicate_links in group.groupby("replicate"):
                eligible = blocks.loc[blocks.host_id.eq(host_id) & blocks.replicate.eq(replicate)].sort_values("start")
                background, cursor = [], 0
                for block in eligible.itertuples():
                    if overlap((block.start, block.end), fp):
                        continue
                    a, b = int(block.start)-ws, int(block.end)-ws
                    reference = dna[a:b]
                    assert reference == block.reference_sequence
                    seed = int(digest(f"end_cont_presp2:20261013:{host_id}:{block.start}:{block.end}:{replicate}")[:16], 16)
                    assert seed == int(block.seed)
                    shuffled = shuffle_block(reference, seed)
                    assert shuffled == block.shuffled_sequence
                    background.extend([dna[cursor:a], shuffled])
                    cursor = b
                background.append(dna[cursor:])
                background = "".join(background)
                for a, b in exons:
                    assert background[a:b] == dna[a:b]
                bg_ids = replicate_links.background_sequence_id.unique()
                assert len(bg_ids) == 1
                sequences = [(bg_ids[0], background, "all_screened_shuffled")]
                for link in replicate_links.itertuples():
                    pair = pairs.loc[link.pair_uid]
                    fs, fe = int(pair.verified_start)-ws, int(pair.verified_end)-ws
                    focal = background[:fs] + dna[fs:fe] + background[fe:]
                    sequences.append((link.focal_sequence_id, focal, "focal_restored"))
                for sid, sequence, condition in sequences:
                    archived = scores.loc[sid]
                    expected = archived.sequence_sha256
                    assert isinstance(expected, str) and digest(sequence) == expected, sid
                    if pd.notna(archived.region_intervals_0based):
                        archived_intervals = json.loads(archived.region_intervals_0based)
                        assert list(map(list, exons)) == archived_intervals, sid
                    writer.register(sid, sequence, exons, "target_exon_union", condition=condition,
                                    host_id=host_id, replicate=int(replicate))
                    matched += 1
    links.to_csv(writer.out / "pair_replicates.tsv", sep="\t", index=False)
    return paths, {"pairs": len(pairs), "pair_replicates": len(links), "hash_checks": matched,
                   "hosts": len(cache), "sequence_length": 1048576, "replicates": [1, 2, 3],
                   "seed": 20261013, "score_reuse": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("context", choices=["reporter", "endogenous"])
    parser.add_argument("--constructs-dir", type=Path, required=True)
    parser.add_argument("--pairs", type=Path)
    parser.add_argument("--ingenome-dir", type=Path)
    parser.add_argument("--fasta", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-pairs", type=int)
    parser.add_argument("--shards", type=int, default=32)
    parser.add_argument("--check-only", action="store_true")
    args = parser.parse_args()
    if args.shards < 1 or args.max_pairs is not None and args.max_pairs < 1:
        parser.error("--shards and --max-pairs must be positive")
    if args.context == "reporter" and not args.pairs:
        parser.error("reporter requires --pairs")
    if args.context == "endogenous" and (not args.fasta or not args.ingenome_dir):
        parser.error("endogenous requires --fasta and --ingenome-dir")
    writer = Writer(args.out, args.check_only, args.shards)
    paths, report = (reporter if args.context == "reporter" else endogenous)(args, writer)
    writer.close()
    report.update(distinct_sequences=len(writer.seen), check_only=args.check_only,
                  subset=args.max_pairs, shards=args.shards)
    (args.out / "build_report.json").write_text(json.dumps(report, indent=2) + "\n")
    provenance.write(args.out, step=f"mpra_prepare_{args.context}", inputs=paths,
                     outputs={"manifest": args.out / "sequence_manifest.tsv",
                              "regions": args.out / "region_manifest.tsv",
                              "report": args.out / "build_report.json"}, parameters=report,
                     code=[__file__, constructs.__file__],
                     notes="Reference FASTA is external; exact output hashes checked against released designs.")
    print(json.dumps(report))


if __name__ == "__main__":
    main()
