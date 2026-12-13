import platform
import random
from pathlib import Path

# class
import utility

CHAIN_LEN = (1, 10) # number of consecutive reference intervals in a chain (drawn per chain); 1 is an interval without a chain


def bed12(chrom, blocks, name):
    """One BED12 line for a chain of (start, end) blocks."""
    start, end = blocks[0][0], blocks[-1][1]
    return (f"{chrom}\t{start}\t{end}\t{name}\t0\t+\t{start}\t{end}\t0\t{len(blocks)}\t"
            f"{','.join(str(e - s) for s, e in blocks)}\t{','.join(str(s - start) for s, _ in blocks)}\n")


class SimBED:
    def __init__(self, options, intvlnums):
        self.options = options
        self.intvlnums = intvlnums
        self.gs_start, self.gs_end = [int(x) for x in options.gapsize.split("-")] # min and max gap size

    def init_chroms(self):
        """Initialize the chromosomes"""
        chroms = {}
        # consists of a list of chromosome that haven't exeeded a maximum length
        chroms["all"] = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY'] # main chromosomes
        firstchrom = random.choice(chroms["all"]) # randomly select a chromosome
        chroms["space-left"] = [firstchrom] # start with a single chromosome (e.g. chr1)
        chroms["all"].remove(firstchrom) # remove the chromosome from the list (e.g. chr1)
        chroms["leftgap"] = {} # contains the end position of the last gap (left of interval)
        chroms["intvl"] = {} # stores the number of intervals on each chromosome
        for chrom in chroms["space-left"]:
            chroms["leftgap"][chrom] = {}
            chroms["intvl"][chrom] = 0
        return chroms

    def select_chrom(self, chroms):
        """Randomly select a chromosome"""
        # check if at least one has less than 10 intervals
        if len(chroms["all"]) > 0: # only if there are (main) chromosomes left
            if all(num >= 10 for num in chroms["intvl"].values()): # no chromosome left with less than 10 intervals
                nextchrom = random.choice(chroms["all"]) # randomly select a chromosome
                chroms["all"].remove(nextchrom) # remove the chromosome from the list
                chroms["space-left"].append(nextchrom) # add a new chromosome
                chroms["leftgap"][nextchrom] = {} # reset the gap
                chroms["intvl"][nextchrom] = 0 # reset the interval counter

        selection = random.choice(chroms["space-left"])
        if chroms["leftgap"][selection] == {}: # no interval has been placed on this chromosome (yet)
            # therefore simulate a gap
            chroms["leftgap"][selection] = self.simulate_gap(1, random.randint(self.gs_start, self.gs_end))
            return selection
        elif chroms["leftgap"][selection]["end"] < self.options.max_chromlen:
            return selection
        else: # chromosome is full, continue on a new scaffold
            chroms["space-left"].remove(selection)
            scaffolds = [chrom for chrom in chroms["leftgap"] if "SCF" in chrom]
            scaffold_name = f"SCF{len(scaffolds)+1}"
            chroms["space-left"].append(scaffold_name)
            chroms["leftgap"][scaffold_name] = self.simulate_gap(1, random.randint(self.gs_start, self.gs_end))
            chroms["intvl"][scaffold_name] = 0
            return scaffold_name

    def simulate_gap(self, start, end):
        gap = {}
        gap["start"] = start
        gap["end"] = end
        gap["mid"] = int((start + end) // 2)
        return gap

    def update_intvl_counter(self, chroms, chrom):
        chroms["intvl"][chrom] += 1 # every chromosome is registered with 0 by select_chrom

    def create_datadirs(self, datadir):
        refdir = datadir / "ref"

        truthdirs = {}
        truthdirs["basic"] = datadir / "basic" / "truth"
        truthdirs["complex"] = datadir / "complex" / "truth"

        querydirs = {}
        querydirs["basic"] = {}
        for query in utility.BASIC_QUERIES:
            querydirs["basic"][query] = datadir / "basic" / "query" / query
        querydirs["complex"] = {}
        querydirs["complex"]["mult"] = datadir / "complex" / "query" / "mult"

        # create folder
        refdir.mkdir(parents=True, exist_ok=True)
        truthdirs["basic"].mkdir(parents=True, exist_ok=True)
        truthdirs["complex"].mkdir(parents=True, exist_ok=True)
        for querydir in querydirs["basic"].values():
            querydir.mkdir(parents=True, exist_ok=True)
        querydirs["complex"]["mult"].mkdir(parents=True, exist_ok=True)

        return refdir, truthdirs, querydirs

    def open_datafiles(self, label, refdir, truthdirs, querydirs):
        datafiles = {}
        datafiles["ref"] = open(refdir / f"{label}.bed", 'w')
        datafiles["truth-basic"] = open(truthdirs["basic"] / f"{label}.bed", 'w')
        datafiles["queries-basic"] = {}
        for key in querydirs["basic"].keys():
            datafiles["queries-basic"][key] = open(querydirs["basic"][key] / f"{label}.bed", 'w')

        return datafiles

    def close_datafiles_basic(self, datafiles):
        """Close all (basic) datafiles"""
        datafiles["truth-basic"].close()
        for key in datafiles["queries-basic"].keys():
            datafiles["queries-basic"][key].close()

    def sort_datafiles(self, label, truthdirs, querydirs):
        """Sort the basic truth and query files"""
        utility.sort_BED(truthdirs["basic"] / f"{label}.bed", truthdirs["basic"] / f"{label}_sorted.bed")
        for querydir in querydirs["basic"].values():
            utility.sort_BED(querydir / f"{label}.bed", querydir / f"{label}_sorted.bed")

    def subset_basic_queryfiles(self, querydirs, label, num):
        """Random samples of 10%, 20%, ..., 100% of the queries of every basic type, in random order (as `shuf -n` gave them before #15)"""
        for key in querydirs["basic"].keys():
            with open(querydirs["basic"][key] / f"{label}.bed") as fh:
                lines = fh.readlines() # one query per interval
            for subset in range(10,101,10):
                outfile = querydirs["basic"][key] / f"{label}_{subset}p.bed"
                with open(outfile, 'w') as subset_bed:
                    subset_bed.writelines(random.sample(lines, int(num * (subset / 100))))
                utility.sort_BED(outfile, querydirs["basic"][key] / f"{label}_{subset}p_sorted.bed")

    def sim_intervals(self):
        outpath = Path(self.options.datadir) / "sim" / self.options.simname / "BED"
        refdir, truthdirs, querydirs = self.create_datadirs(outpath)
        is_start, is_end = [int(x) for x in self.options.intvlsize.split("-")]

        # seed once, so that the same seed and parameters give the same data; the seed is recorded for unseeded runs (#15)
        seed = self.options.seed if self.options.seed is not None else random.randrange(2**32)
        random.seed(seed)

        for label, num in self.intvlnums.items():
            print(f"Simulate intervals for {label}:{num}...")
            # the record of the run next to the label's data: replaced with it, kept when another label is added later;
            # the full -n list is in it, since the labels consume the random stream in order
            with open(outpath / f"{label}_parameters.txt", "w") as fh:
                fh.write(f"seed\t{seed}\npython\t{platform.python_version()}\n") # the draws of `random` are an implementation detail of CPython
                for key in ("intvlnums", "intvlsize", "gapsize", "max_chromlen", "max_span"):
                    fh.write(f"{key}\t{getattr(self.options, key)}\n")
                if self.options.chains: # only with --chains, so the record of a default run is unchanged
                    fh.write(f"chains\t{CHAIN_LEN[0]}-{CHAIN_LEN[1]}\n")
            datafiles = self.open_datafiles(label, refdir, truthdirs, querydirs)

            chroms = self.init_chroms()

            for i in range(1, (int(num))+1):
                chrom = self.select_chrom(chroms)
                intvl = {} # create/simulate new interval
                intvl["id"] = f"intvl_{i}" # create an interval ID
                intvl["chrom"] = chrom
                intvl["start"] = chroms["leftgap"][chrom]["end"]+1
                intvl_size = random.randint(is_start, is_end)
                intvl["end"] = intvl["start"] + (intvl_size-1)
                intvl["mid"] = int((intvl["start"] + intvl["end"]) // 2) # determine middle of interval

                # update counter
                self.update_intvl_counter(chroms, chrom)

                rightgap = self.simulate_gap(intvl["end"]+1, intvl["end"]+1+random.randint(self.gs_start, self.gs_end))

                self.sim_basic_queries(chroms, datafiles, intvl, rightgap)

            datafiles["ref"].close() # close the reference file
            self.close_datafiles_basic(datafiles) # close the basic datafiles
            utility.sort_BED(refdir / f"{label}.bed", refdir / f"{label}_sorted.bed") # sort the reference file
            self.sort_datafiles(label, truthdirs, querydirs) # sort the truth and query files

            # basic queries should also be subsetted
            self.subset_basic_queryfiles(querydirs, label, num)

            # create file for chrlens
            fh_chromlens = open(outpath / f"{label}_chromlens.txt",'w')
            for chrom in chroms["leftgap"]:
                if chroms["leftgap"][chrom] != {}:
                    fh_chromlens.write(f"{chrom}\t{chroms['leftgap'][chrom]['end']}\n")
                else:
                    fh_chromlens.write(f"{chrom}\t0\n")
            fh_chromlens.close()

            # create file for chrnums (number of intervals on each chromosome)
            fh_chrnums = open(outpath / f"{label}_chrnums.txt",'w')
            for chrom in chroms["intvl"]:
                fh_chrnums.write(f"{chrom}\t{chroms['intvl'][chrom]}\n")
            fh_chrnums.close()

            self.sim_complex_queries(refdir, truthdirs, querydirs, num, label)

            for stale in (outpath / "chain").rglob(f"{label}[._]*"): # chain data of an earlier run describes another reference
                stale.unlink()
            if self.options.chains:
                self.sim_chain_queries(outpath, refdir, label, seed)

    def sim_chain_queries(self, outpath, refdir, label, seed):
        """Chain data (#85): consecutive intervals of the sorted reference are grouped into chains, and two query types
        are written with their truth. chain-lookup: one interval inside a member (expected: every member of its chain),
        inside a gap between two members (expected: nothing) or inside an interval without a chain (expected: that
        interval). chain-match: a chain as one BED12 line, built from a reference chain by a known edit; a block matches
        a member when start and end are equal, the start of the first and the end of the last block are free.
        The members are read as half-open BED intervals, like the tools read them."""
        rng = random.Random(f"{seed}:{label}:chain") # its own stream, so the other data is the same with and without --chains
        with open(refdir / f"{label}_sorted.bed") as fh:
            ref = [(chrom, int(start), int(end), name) for chrom, start, end, name in (line.split() for line in fh)]

        dirs = {key: outpath / "chain" / sub for key, sub in [("ref", "ref"), ("q-lookup", "query/chain-lookup"),
                ("q-match", "query/chain-match"), ("t-lookup", "truth/chain-lookup"), ("t-match", "truth/chain-match")]}
        for path in dirs.values():
            path.mkdir(parents=True, exist_ok=True)

        def inside(lo, hi):
            """a random interval [start, end) with lo <= start < end <= hi"""
            start = rng.randint(lo, hi - 1)
            return start, rng.randint(start + 1, hi)

        def free_ends(blocks):
            """the two outer ends are not compared: move them inside their member"""
            blocks = list(blocks)
            blocks[0] = (rng.randint(blocks[0][0], blocks[0][1] - 1), blocks[0][1])
            blocks[-1] = (blocks[-1][0], rng.randint(blocks[-1][0] + 1, blocks[-1][1]))
            return blocks

        # the index of the members is built from ref/<label>_sorted.bed and <label>_links.tsv; the heads files add one
        # span record per chain with a first:<chain> link, which `genogrove match` needs
        with open(dirs["ref"] / f"{label}_links.tsv", "w") as links, open(dirs["ref"] / f"{label}_heads_links.tsv", "w") as heads_links, \
             open(dirs["ref"] / f"{label}_heads.bed", "w") as heads, open(dirs["ref"] / f"{label}_chains.bed", "w") as chains, \
             open(dirs["q-lookup"] / f"{label}.bed", "w") as q_lookup, open(dirs["t-lookup"] / f"{label}.tsv", "w") as t_lookup, \
             open(dirs["q-match"] / f"{label}.bed", "w") as q_match, open(dirs["t-match"] / f"{label}.tsv", "w") as t_match:
            i = chain_no = 0
            while i < len(ref):
                unit = [ref[i]] # the next 1 to 10 intervals of the same chromosome
                size = rng.randint(*CHAIN_LEN)
                while len(unit) < size and i + len(unit) < len(ref) and ref[i + len(unit)][0] == unit[0][0]:
                    unit.append(ref[i + len(unit)])
                i += len(unit)
                chrom, names, blocks = unit[0][0], [member[3] for member in unit], [member[1:3] for member in unit]
                n = len(unit)
                gaps = [(blocks[j][1] + 1, blocks[j + 1][0] - 1) for j in range(n - 1)] # touches no member, also when read as closed
                lookups, matches = [], [] # (start, end, name) and (blocks, name, class, matched): written sorted by position

                if n == 1: # no chain: one block under its own name, so the BED12 file holds every interval
                    chains.write(bed12(chrom, blocks, names[0]))
                    heads.write(f"{chrom}\t{blocks[0][0]}\t{blocks[0][1]}\t{names[0]}\n")
                    lookups.append((*inside(*blocks[0]), f"{names[0]}_lone"))
                    t_lookup.write(f"{names[0]}_lone\t.\t{names[0]}\n")
                else:
                    chain_no += 1
                    chain = f"chain_{chain_no}"
                    chains.write(bed12(chrom, blocks, chain))
                    heads.write(f"{chrom}\t{blocks[0][0]}\t{blocks[-1][1]}\t{chain}\n")
                    heads.writelines(f"{chrom}\t{start}\t{end}\t{name}\n" for (start, end), name in zip(blocks, names))
                    heads_links.write(f"{chain}\t{names[0]}\tfirst:{chain}\n")
                    for a, b in zip(names, names[1:]):
                        links.write(f"{a}\t{b}\tnext:{chain}\n")
                        heads_links.write(f"{a}\t{b}\tnext:{chain}\n")

                    lookups.append((*inside(*rng.choice(blocks)), f"{chain}_member"))
                    t_lookup.write(f"{chain}_member\t{chain}\t{','.join(names)}\n")
                    gap = rng.choice(gaps)
                    if gap[0] < gap[1]:
                        lookups.append((*inside(*gap), f"{chain}_gap"))
                        t_lookup.write(f"{chain}_gap\t.\t.\n")

                    if min(end - start for start, end in blocks) >= 3: # room to move a boundary and both ends
                        matches.append((free_ends(blocks), "exact", "full", n))
                        if n >= 3:
                            k = rng.randint(2, n - 1)
                            j = rng.randint(0, n - k)
                            matches.append((free_ends(blocks[j:j + k]), "subchain", "contained", k))
                            j = rng.randint(1, n - 2)
                            matches.append((free_ends(blocks[:j] + blocks[j + 1:]), "skipped", "partial", n - 1))
                        # one compared boundary moved into its member: the end of a block but the last, or the start of a block but the first
                        j, side = rng.choice([(j, 1) for j in range(n - 1)] + [(j, 0) for j in range(1, n)])
                        shifted = [list(block) for block in blocks]
                        shifted[j][side] += (-1 if side else 1) * rng.randint(1, blocks[j][1] - blocks[j][0] - 1)
                        matches.append((free_ends(map(tuple, shifted)), "shifted", "partial", n - 1))
                        # every compared boundary moved: the blocks overlap their members, none matches
                        moved = []
                        for j, (start, end) in enumerate(blocks):
                            a = rng.randint(1, end - start - 2) if j > 0 else 0
                            b = rng.randint(1, end - start - 1 - a) if j < n - 1 else 0
                            moved.append((start + a, end - b))
                        matches.append((free_ends(moved), "overlap", "partial", 0))
                    if n >= 3 and all(lo < hi for lo, hi in gaps): # a chain in the gaps of this one: no member under any block
                        matches.append(([inside(*gap) for gap in gaps], "none", ".", 0))

                q_lookup.writelines(f"{chrom}\t{start}\t{end}\t{name}\n" for start, end, name in sorted(lookups))
                for query, case, match_class, matched in sorted(matches, key=lambda m: (m[0][0][0], m[0][-1][1])):
                    q_match.write(bed12(chrom, query, f"{chain}_{case}"))
                    t_match.write(f"{chain}_{case}\t{'.' if case == 'none' else chain}\t{match_class}\t{matched}\t{len(query)}\n")

        # random samples of 10%, 20%, ..., 100% of the lookup queries, like the basic queries; kept in sorted order
        with open(dirs["q-lookup"] / f"{label}.bed") as fh:
            lines = fh.readlines()
        for subset in range(10, 101, 10):
            picked = sorted(rng.sample(range(len(lines)), int(len(lines) * subset / 100)))
            with open(dirs["q-lookup"] / f"{label}_{subset}p.bed", "w") as fh:
                fh.writelines(lines[j] for j in picked)

    def sim_basic_queries(self, chroms, datafiles, intvl, rightgap):
        intvl_id = intvl["id"]
        chrom = intvl["chrom"]
        start_intvl = intvl["start"]
        end_intvl = intvl["end"]
        mid_intvl = intvl["mid"]

        # write reference and perfect query (is the same)
        datafiles["ref"].write(f"{chrom}\t{start_intvl}\t{end_intvl}\t{intvl_id}\n")
        datafiles["queries-basic"]["perfect"].write(f"{chrom}\t{start_intvl}\t{end_intvl}\t{intvl_id}_perfect\n")

        # write partial (5' and 3') overlaps
        start_partial_5p = random.randint(chroms["leftgap"][chrom]["mid"]+1, start_intvl-1)
        end_partial_5p = random.randint(start_intvl+1, mid_intvl)
        datafiles["queries-basic"]["5p-partial"].write(f"{chrom}\t{start_partial_5p}\t{end_partial_5p}\t{intvl_id}_5p\n")
        start_partial_3p = random.randint(mid_intvl+1, end_intvl-1)
        end_partial_3p = random.randint(end_intvl+1, rightgap["mid"])
        datafiles["queries-basic"]["3p-partial"].write(f"{chrom}\t{start_partial_3p}\t{end_partial_3p}\t{intvl_id}_3p\n")

        # write enclosing (containing) intervals (both with respect to query and reference)
        start_contained = random.randint(start_intvl, mid_intvl) # query enclosed by reference
        end_contained = random.randint(mid_intvl+1, end_intvl)
        datafiles["queries-basic"]["contained"].write(f"{chrom}\t{start_contained}\t{end_contained}\t{intvl_id}_contained\n")
        start_enclosed = random.randint(chroms["leftgap"][chrom]["mid"]+1, start_intvl-1)
        end_enclosed = random.randint(end_intvl+1, rightgap["mid"])
        datafiles["queries-basic"]["enclosed"].write(f"{chrom}\t{start_enclosed}\t{end_enclosed}\t{intvl_id}_enclosed\n")

        # add no overlaps (falls within gaps)
        datafiles["queries-basic"]["perfect-gap"].write(f"{chrom}\t{chroms['leftgap'][chrom]['start']}\t{chroms['leftgap'][chrom]['end']}\t{intvl_id}_perfect-gap\n")
        end_left_adjacent = random.randint(chroms["leftgap"][chrom]["mid"]+1, chroms["leftgap"][chrom]["end"])
        datafiles["queries-basic"]["left-adjacent-gap"].write(f"{chrom}\t{chroms['leftgap'][chrom]['start']}\t{end_left_adjacent}\t{intvl_id}_left-adjacent\n")
        start_right_adjacent = random.randint(chroms["leftgap"][chrom]["start"], chroms["leftgap"][chrom]["mid"])
        datafiles["queries-basic"]["right-adjacent-gap"].write(f"{chrom}\t{start_right_adjacent}\t{chroms['leftgap'][chrom]['end']}\t{intvl_id}_right-adjacent\n")
        start_mid_gap1 = random.randint(chroms["leftgap"][chrom]["start"], chroms["leftgap"][chrom]["mid"])
        end_mid_gap1 = random.randint(chroms["leftgap"][chrom]["mid"]+1, chroms["leftgap"][chrom]["end"])
        datafiles["queries-basic"]["mid-gap1"].write(f"{chrom}\t{start_mid_gap1}\t{end_mid_gap1}\t{intvl_id}_mid-gap1\n")
        start_mid_gap2 = random.randint(chroms["leftgap"][chrom]["start"], chroms["leftgap"][chrom]["mid"])
        end_mid_gap2 = random.randint(chroms["leftgap"][chrom]["mid"]+1, chroms["leftgap"][chrom]["end"])
        datafiles["queries-basic"]["mid-gap2"].write(f"{chrom}\t{start_mid_gap2}\t{end_mid_gap2}\t{intvl_id}_mid-gap2\n")

        # also write entries to truth
        datafiles["truth-basic"].write(f"{chrom}\t{start_partial_5p}\t{end_partial_5p}\t{chrom}\t{start_intvl}\t{end_intvl}\t{intvl_id}_5p:{intvl_id}\n")
        datafiles["truth-basic"].write(f"{chrom}\t{start_partial_3p}\t{end_partial_3p}\t{chrom}\t{start_intvl}\t{end_intvl}\t{intvl_id}_3p:{intvl_id}\n")
        datafiles["truth-basic"].write(f"{chrom}\t{start_contained}\t{end_contained}\t{chrom}\t{start_intvl}\t{end_intvl}\t{intvl_id}_contained:{intvl_id}\n")
        datafiles["truth-basic"].write(f"{chrom}\t{start_enclosed}\t{end_enclosed}\t{chrom}\t{start_intvl}\t{end_intvl}\t{intvl_id}_enclosed:{intvl_id}\n")
        datafiles["truth-basic"].write(f"{chrom}\t{start_intvl}\t{end_intvl}\t{chrom}\t{start_intvl}\t{end_intvl}\t{intvl_id}_perfect:{intvl_id}\n")

        datafiles["truth-basic"].write(f"{chrom}\t{chroms['leftgap'][chrom]['start']}\t{chroms['leftgap'][chrom]['end']}\t{chrom}\t{start_intvl}\t{end_intvl}\t{intvl_id}_perfect-gap:{intvl_id}\n")
        datafiles["truth-basic"].write(f"{chrom}\t{chroms['leftgap'][chrom]['start']}\t{end_left_adjacent}\t{chrom}\t{start_intvl}\t{end_intvl}\t{intvl_id}_left-adjacent:{intvl_id}\n")
        datafiles["truth-basic"].write(f"{chrom}\t{start_right_adjacent}\t{chroms['leftgap'][chrom]['end']}\t{chrom}\t{start_intvl}\t{end_intvl}\t{intvl_id}_right-adjacent:{intvl_id}\n")
        datafiles["truth-basic"].write(f"{chrom}\t{start_mid_gap1}\t{end_mid_gap1}\t{chrom}\t{start_intvl}\t{end_intvl}\t{intvl_id}_mid-gap1:{intvl_id}\n")
        datafiles["truth-basic"].write(f"{chrom}\t{start_mid_gap2}\t{end_mid_gap2}\t{chrom}\t{start_intvl}\t{end_intvl}\t{intvl_id}_mid-gap2:{intvl_id}\n")

        chroms["leftgap"][chrom] = rightgap # make rightgap to leftgap (for next iteration)

    def sim_complex_queries(self, refdir, truthdirs, querydirs, num, label):
        reffile = refdir / f"{label}_sorted.bed" # reference file
        truthfile = truthdirs["complex"] / f"{label}.bed"

        outpath = Path(self.options.datadir) / "sim" / self.options.simname / "BED"
        with open(outpath / f"{label}_chrnums.txt") as fh:
            maxchrms = max((int(line.split("\t")[1]) for line in fh), default=0) # maximum number of intervals on a chromosome
        if self.options.max_span: # queries do not cover more than max_span intervals
            maxchrms = min(maxchrms, self.options.max_span)
        bins = {}
        frac10 = int(maxchrms * 0.1)
        for i in range(1,11):
            start = frac10*(i-1)+1
            end = frac10*i
            bins[(start, end)] = open(querydirs["complex"]["mult"] / f"{label}_{i*10}bin.bed", 'w')

        fh_truth = open(truthfile, 'w')

        fh = open(reffile, 'r')
        curr_chr = ""
        intvls = []
        for line in fh:
            splitted = line.strip().split("\t")
            chrom = splitted[0]

            if curr_chr != "" and curr_chr != chrom:
                self.sim_overlaps(intvls, bins, fh_truth)
                intvls = []

            intvls.append(splitted)
            curr_chr = chrom

        if len(intvls) > 1: # simulate if still intervals left
            self.sim_overlaps(intvls, bins, fh_truth)

        fh.close()
        for i in bins.keys():
            bins[i].close()
        fh_truth.close()

    def sim_overlaps(self, intvls, bins, fh_truth):
        intvlnum = len(intvls)
        if intvlnum > 1:
            chrom = intvls[0][0]
            for i in range(2, min(intvlnum, self.options.max_span or intvlnum)+1):
                start_intvl = random.randint(0, intvlnum-i)
                end_intvl = start_intvl + i - 1

                query_start = intvls[start_intvl][1]
                query_end = intvls[end_intvl][2]

                for bnds in bins.keys():
                    if i >= bnds[0] and i <= bnds[1]:
                        bins[bnds].write(f"{chrom}\t{query_start}\t{query_end}\tmult_{i}\n")
                        break

                fh_truth.write(f"{chrom}\t{query_start}\t{query_end}\tmult_{i}\t{i}\n")
