"""Checks for the simulator.
Run with `python3 tests/core/test_simulator.py` (or pytest). No external tools needed."""
import contextlib
import glob
import io
import platform
import sys
import tempfile
import types
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[2] / "segmeter"))
from simulator import SimBED


def test_select_chrom_scaffold():
    """A full chromosome is replaced by a scaffold that starts with a gap; the scaffold name counts the
    existing scaffolds (#7 fixed a membership test that always gave SCF1)."""
    sim = SimBED(types.SimpleNamespace(gapsize="100-100", max_chromlen=1000), {})
    chroms = {"all": [], "space-left": ["chr1"], "intvl": {"chr1": 10},
              "leftgap": {"chr1": {"start": 1, "end": 1000, "mid": 500}}}
    assert sim.select_chrom(chroms) == "SCF1"
    assert chroms["space-left"] == ["SCF1"] and chroms["intvl"]["SCF1"] == 0
    assert chroms["leftgap"]["SCF1"] == {"start": 1, "end": 100, "mid": 50}
    chroms["leftgap"]["SCF1"]["end"] = 1000 # SCF1 is full too
    assert sim.select_chrom(chroms) == "SCF2"


def test_max_span():
    intvls = [["chr1", str(i * 100), str(i * 100 + 50)] for i in range(200)]
    for max_span, expected in [(None, 199), (1000, 199), (50, 49)]: # spans 2..200 and 2..50
        sim = SimBED(types.SimpleNamespace(gapsize="100-100", max_span=max_span), {})
        queries, truth = io.StringIO(), io.StringIO()
        sim.sim_overlaps(intvls, {(1, 200): queries}, truth)
        spans = [int(line.split("\t")[4]) for line in truth.getvalue().splitlines()]
        assert spans == list(range(2, expected + 2))
        assert len(queries.getvalue().splitlines()) == expected


def test_max_span_bins():
    """The decile bins are computed from the capped span, and every bin query has a truth entry."""
    intvls = 1005 # one chromosome with more intervals than the cap
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "sim" / "sim_001" / "BED"
        sim = SimBED(types.SimpleNamespace(gapsize="100-100", max_span=1000, datadir=tmp, simname="sim_001"), {})
        refdir, truthdirs, querydirs = sim.create_datadirs(out)
        with open(refdir / "L_sorted.bed", "w") as fh:
            fh.writelines(f"chr1\t{i * 100}\t{i * 100 + 50}\tintvl_{i}\n" for i in range(intvls))
        (out / "L_chrnums.txt").write_text(f"chr1\t{intvls}\n")
        sim.sim_complex_queries(refdir, truthdirs, querydirs, intvls, "L")

        truth = {tuple(l.split("\t")[:3]) for l in open(truthdirs["complex"] / "L.bed")}
        assert len(truth) == 999 # spans 2..1000
        bins = {}
        for f in glob.glob(str(querydirs["complex"]["mult"] / "L_*bin.bed")):
            spans = [int(l.split("\t")[3].split("_")[1]) for l in open(f)]
            bins[int(Path(f).stem.split("_")[1].rstrip("bin"))] = spans
            assert all(tuple(l.split("\t")[:3]) in truth for l in open(f))
        assert sorted(bins) == list(range(10, 101, 10))
        assert (min(bins[100]), max(bins[100])) == (901, 1000)
        assert sum(len(s) for s in bins.values()) == 999 # every span is in exactly one bin


def simulate(tmp, seed, num=10, chains=False):
    """A full `segmeter sim -n 10` run; returns the simulation folder and every file in it, relative path -> bytes."""
    options = types.SimpleNamespace(datadir=tmp, simname="sim_001", intvlnums=str(num), intvlsize="100-10000", gapsize="100-5000",
                                    max_chromlen=1000000000, max_span=None, seed=seed, chains=chains)
    with contextlib.redirect_stdout(io.StringIO()): # "Simulate intervals for ..."
        SimBED(options, {str(num): num}).sim_intervals()
    out = Path(tmp) / "sim" / "sim_001" / "BED"
    return out, {str(p.relative_to(out)): p.read_bytes() for p in out.rglob("*") if p.is_file()}


def test_seed():
    """The same seed gives the same data, another seed other data, an unseeded run records the seed it drew, and the record
    lives next to the label's data, so a later run of the same label replaces it (#15)."""
    with tempfile.TemporaryDirectory() as a, tempfile.TemporaryDirectory() as b, tempfile.TemporaryDirectory() as c:
        out, files_a = simulate(a, None)
        params = dict(line.split("\t") for line in (out / "10_parameters.txt").read_text().splitlines())
        assert params["intvlnums"] == "10" and params["max_span"] == "None" and params["python"] == platform.python_version()
        seed = int(params["seed"])
        _, files_b = simulate(b, seed)
        _, files_c = simulate(c, seed + 1)
        assert files_a == files_b
        assert files_a["ref/10.bed"] != files_c["ref/10.bed"]
        assert len(files_a["basic/query/perfect/10_30p.bed"].splitlines()) == 3 # 30% of 10 queries
        assert len({l for f in files_a if f.startswith("basic/query/perfect/10_") for l in files_a[f].splitlines()}) == 10 # samples of the 10 queries
        _, files_d = simulate(a, seed + 1) # the same label again: data and record replaced together
        assert files_d == files_c and (out / "10_parameters.txt").read_text().startswith(f"seed\t{seed + 1}\n")


def test_chains():
    """`--chains` (#85) leaves the other data as it is, and the truth of both chain query types equals what an
    independent reading of the written files gives: the members a lookup query overlaps and their chain, and the
    class of a chain query against every chain it has a block on (boundaries equal, the two outer ends free)."""
    with tempfile.TemporaryDirectory() as a, tempfile.TemporaryDirectory() as b:
        out, files = simulate(a, 7, num=1000, chains=True)
        _, plain = simulate(b, 7, num=1000)
        params = files.pop("1000_parameters.txt")
        assert params == plain.pop("1000_parameters.txt") + b"chains\t1-10\n"
        assert {f: data for f, data in files.items() if not f.startswith("chain/")} == plain
        assert simulate(b, 7, num=1000, chains=True)[1]["chain/query/chain-match/1000.bed"] == files["chain/query/chain-match/1000.bed"]

        def rows(name):
            return [line.split("\t") for line in files[name].decode().splitlines()]

        ref = {name: (chrom, int(start), int(end)) for chrom, start, end, name in rows("ref/1000_sorted.bed")}
        chain_of, members = {}, {} # from the links file alone
        for a_name, b_name, text in rows("chain/ref/1000_links.tsv"):
            chain = text.split(":")[1]
            assert text == f"next:{chain}" and ref[a_name][0] == ref[b_name][0] and ref[a_name][2] < ref[b_name][1]
            for name in (a_name, b_name):
                assert chain_of.setdefault(name, chain) == chain # a member of one chain only
                if name not in members.setdefault(chain, []):
                    members[chain].append(name)
        heads = {name: (chrom, int(start), int(end)) for chrom, start, end, name in rows("chain/ref/1000_heads.bed")}
        assert {name: heads[name] for name in ref} == ref # the heads reference holds every interval and one span per chain
        assert {name for name in heads if name not in ref} == set(members)
        firsts = [row for row in rows("chain/ref/1000_heads_links.tsv") if row[2].startswith("first:")]
        assert sorted(firsts) == sorted([chain, names[0], f"first:{chain}"] for chain, names in members.items())
        for row in rows("chain/ref/1000_chains.bed"): # BED12: the blocks are the members, the span is the head
            chrom, start, name, count = row[0], int(row[1]), row[3], int(row[9])
            blocks = [(chrom, start + int(o), start + int(o) + int(s)) for s, o in zip(row[10].split(","), row[11].split(","))]
            assert blocks == [ref[m] for m in members.get(name, [name])] and count == len(blocks) # an interval without a chain is one block
            assert heads[name] == (chrom, start, int(row[2])) == (chrom, blocks[0][1], blocks[-1][2])
        assert {row[3] for row in rows("chain/ref/1000_chains.bed")} == set(members) | (set(ref) - set(chain_of))

        def overlapped(chrom, start, end): # half-open, as the tools read BED
            return [name for name, (c, s, e) in ref.items() if c == chrom and s < end and start < e]

        all_lookups = rows("chain/query/chain-lookup/1000.bed")
        for subset in range(10, 101, 10): # the subsets are samples of the queries, in their order
            sample = rows(f"chain/query/chain-lookup/1000_{subset}p.bed")
            assert len(sample) == int(len(all_lookups) * subset / 100) and sample == [row for row in all_lookups if row in sample]
        lookup = {name: (chrom, int(start), int(end)) for chrom, start, end, name in all_lookups}
        truth = rows("chain/truth/chain-lookup/1000.tsv")
        assert len(truth) == len(lookup) and {name.rsplit("_", 1)[1] for name in lookup} == {"member", "gap", "lone"}
        for name, chain, expected in truth:
            hits = overlapped(*lookup[name])
            assert len(hits) == (0 if name.endswith("_gap") else 1)
            found = members.get(chain_of.get(hits[0]), hits) if hits else []
            assert (chain, expected.split(",")) == (chain_of.get(hits[0], ".") if hits else ".", found or ["."])
            if not hits: # a gap query lies inside its chain and touches no member, also when read as closed
                chrom, start, end = lookup[name]
                assert heads[name.rsplit("_", 1)[0]][1] < start and end < heads[name.rsplit("_", 1)[0]][2]
                assert not overlapped(chrom, start - 1, end + 1)

        queries = {}
        for row in rows("chain/query/chain-match/1000.bed"):
            start = int(row[1])
            queries[row[3]] = [(row[0], start + int(o), start + int(o) + int(s)) for s, o in zip(row[10].split(","), row[11].split(","))]
            assert len(queries[row[3]]) == int(row[9]) and queries[row[3]][-1][2] == int(row[2])
        truth = rows("chain/truth/chain-match/1000.tsv")
        assert len(truth) == len(queries)
        assert {(name.rsplit("_", 1)[1], cls) for name, _, cls, _, _ in truth} == {
            ("exact", "full"), ("subchain", "contained"), ("skipped", "partial"), ("shifted", "partial"), ("overlap", "partial"), ("none", ".")}
        for name, chain, cls, matched, total in truth:
            blocks = queries[name]
            hits = [overlapped(*block) for block in blocks]
            assert int(total) == len(blocks) and {chain_of[h] for hit in hits for h in hit} == ({chain} - {"."})
            if chain == ".":
                assert (cls, matched) == (".", "0")
                continue
            assert all(len(hit) == 1 for hit in hits) # every block lies on one member
            equal = [(i == 0 or block[1] == ref[hit[0]][1]) and (i == len(blocks) - 1 or block[2] == ref[hit[0]][2])
                     for i, (block, hit) in enumerate(zip(blocks, hits))]
            index = [members[chain].index(hit[0]) for hit in hits]
            consecutive = index == list(range(index[0], index[0] + len(index)))
            expected = "partial" if not (all(equal) and consecutive) else "full" if len(index) == len(members[chain]) else "contained"
            assert (cls, int(matched)) == (expected, sum(equal)), (name, cls, matched, expected, sum(equal))

        _, again = simulate(a, 7, num=1000) # the same label without --chains: no chain data of the old reference is left
        assert not any(f.startswith("chain/") for f in again)


if __name__ == "__main__":
    test_chains()
    test_select_chrom_scaffold()
    test_max_span()
    test_max_span_bins()
    test_seed()
    print("ok")
