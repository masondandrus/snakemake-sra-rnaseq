"""The committed read-level fixture is what its generator writes, and its reads
are what the generator says they are."""
import collections
import gzip
import importlib.util
import pathlib
import runpy
import types
import zlib

import numpy as np
import pytest

REPO = pathlib.Path(__file__).resolve().parents[2]
DATA = REPO / "tests/reads/data"
READ_LENGTH = 75
SEED_LENGTH = 15
SEED_STEP = 5
COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")


def load_generator():
    spec = importlib.util.spec_from_file_location("make_reads_fixture", REPO / "tests/fixtures/make_reads_fixture.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def generator():
    return load_generator()


@pytest.fixture(scope="module")
def simulated(generator):
    return generator.simulate()


@pytest.fixture(scope="module")
def regenerated(generator, simulated):
    return generator.files(simulated)


def committed_files():
    return {p.relative_to(DATA).as_posix(): p.read_bytes() for p in sorted(DATA.rglob("*")) if p.is_file()}


def content(name, data):
    return gzip.decompress(data) if name.endswith(".gz") else data


def test_regenerating_gives_the_content_of_every_committed_file(regenerated):
    committed = committed_files()
    assert sorted(regenerated) == sorted(committed)
    for name, data in regenerated.items():
        assert content(name, data) == content(name, committed[name]), name


def test_regenerating_gives_the_committed_files_byte_for_byte(regenerated):
    committed = committed_files()
    differing = [name for name, data in regenerated.items() if data != committed[name]]
    if differing and all(name.endswith(".gz") and content(name, regenerated[name]) == content(name, committed[name])
                         for name in differing):
        pytest.skip(f"zlib {zlib.ZLIB_RUNTIME_VERSION} compresses {len(differing)} files to other bytes than the "
                    "zlib 1.3 that wrote the committed files; their contents are equal")
    assert not differing


def test_every_gzip_file_has_a_modification_time_of_zero():
    for name, data in committed_files().items():
        if name.endswith(".gz"):
            assert data[:4] == b"\x1f\x8b\x08\x00" and data[4:8] == b"\x00\x00\x00\x00", name


def test_the_committed_fixture_stays_under_its_size_limit():
    assert sum(len(data) for data in committed_files().values()) < 1_500_000


def read_fasta(path):
    records, name = collections.OrderedDict(), None
    with gzip.open(path, "rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                name = line[1:].strip().decode()
                records[name] = []
            else:
                records[name].append(line.strip())
    return {name: b"".join(parts) for name, parts in records.items()}


def read_fastq(path):
    lines = gzip.decompress(path.read_bytes()).split(b"\n")
    assert lines[-1] == b"" and (len(lines) - 1) % 4 == 0
    names, sequences, qualities = lines[0:-1:4], lines[1:-1:4], lines[3:-1:4]
    assert all(plus == b"+" for plus in lines[2:-1:4])
    return names, sequences, qualities


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


@pytest.fixture(scope="module")
def reference():
    transcripts = read_fasta(DATA / "reference/transcriptome.fa.gz")
    contigs = read_fasta(DATA / "reference/genome.fa.gz")
    sequences = list(transcripts.values()) + list(contigs.values())
    index = collections.defaultdict(list)
    for number, sequence in enumerate(sequences):
        for position in range(len(sequence) - SEED_LENGTH + 1):
            index[sequence[position:position + SEED_LENGTH]].append((number, position))
    return {"transcripts": transcripts, "contigs": contigs, "sequences": sequences, "index": index}


def placements(read, reference, max_mismatches=6):
    """Every (sequence number, start, strand) at which the read lies, found by its seeds."""
    found = {}
    for strand, query in (("+", read), ("-", reverse_complement(read))):
        for offset in range(0, READ_LENGTH - SEED_LENGTH + 1, SEED_STEP):
            for number, position in reference["index"].get(query[offset:offset + SEED_LENGTH], ()):
                start = position - offset
                if (number, start, strand) in found:
                    continue
                target = reference["sequences"][number][start:start + READ_LENGTH] if start >= 0 else b""
                if len(target) == READ_LENGTH:
                    mismatches = sum(a != b for a, b in zip(query, target))
                    if mismatches <= max_mismatches:
                        found[(number, start, strand)] = mismatches
    return found


def test_the_transcript_headers_carry_what_the_workflow_reads(reference, simulated):
    names = list(reference["transcripts"])
    assert len(names) == 125 and len(simulated["genes"]) == 100
    for name, sequence in reference["transcripts"].items():
        fields = name.split("|")
        assert len(fields) == 9 and fields[8] == ""
        assert fields[0].startswith("ENSMUST") and "." in fields[0]
        assert fields[1].startswith("ENSMUSG") and "." in fields[1]
        assert fields[4].startswith(fields[5] + "-20")
        assert int(fields[6]) == len(sequence) and 600 <= len(sequence) <= 2000
        assert fields[7] in {"protein_coding", "rRNA"}
        assert set(sequence) <= set(b"ACGT")
    assert len(set(reference["transcripts"].values())) == 125
    assert list(reference["contigs"]) == ["chrMini1 1", "chrMini2 2"]


def test_tx2gene_reads_the_fixture_transcriptome(tmp_path):
    out, log = tmp_path / "tx2gene.tsv", tmp_path / "tx2gene.log"
    stand_in = types.SimpleNamespace(input=[str(DATA / "reference/transcriptome.fa.gz")],
                                     output=[str(out)], log=[str(log)])
    runpy.run_path(str(REPO / "workflow/scripts/tx2gene.py"), init_globals={"snakemake": stand_in})
    rows = [line.split("\t") for line in out.read_text().splitlines()]
    truth = [line.split("\t") for line in (DATA / "truth.tsv").read_text().splitlines()][1:]
    assert rows[0] == ["tx_id", "gene_id", "gene_symbol"]
    assert len(rows) == 126 and "wrote 125 transcript-gene pairs" in log.read_text()
    assert all("." not in row[0] and "." not in row[1] for row in rows[1:])
    assert {(row[1], row[2]) for row in rows[1:]} == {(row[0], row[1]) for row in truth}
    per_gene = collections.Counter(row[1] for row in rows[1:])
    assert {row[0]: int(row[3]) for row in truth} == dict(per_gene)


def test_every_read_lies_where_the_simulation_put_it(generator, simulated, reference):
    n_transcripts = len(reference["transcripts"])
    lengths, forward_first, mismatched, bases, pairs, off_target = [], 0, 0, 0, 0, 0
    for run, _sample, _condition, layout, _n in generator.LIBRARIES:
        library = simulated["libraries"][run]
        if layout == "PAIRED":
            mates = [read_fastq(DATA / f"fastq/{run}_{mate}.fastq.gz") for mate in (1, 2)]
            assert mates[0][0] == mates[1][0]
        else:
            mates = [read_fastq(DATA / f"fastq/{run}.fastq.gz")]
        assert len(mates[0][1]) == len(library["source"])
        assert all(len(s) == READ_LENGTH and len(q) == READ_LENGTH
                   for _names, sequences, qualities in mates for s, q in zip(sequences, qualities))
        for i, source in enumerate(library["source"]):
            first = placements(mates[0][1][i], reference)
            strand = "-" if library["reverse"][i] else "+"
            start, length = int(library["start"][i]), int(library["length"][i])
            if source >= 0:
                read_start = start + length - READ_LENGTH if library["reverse"][i] else start
                assert (int(source), read_start, strand) in first, (run, i)
            else:
                off_target += 1
                assert first and all(number >= n_transcripts for number, _start, _strand in first), (run, i)
            mismatched += min(first.values())
            bases += READ_LENGTH
            if layout != "PAIRED":
                continue
            second = placements(mates[1][1][i], reference)
            mismatched += min(second.values())
            bases += READ_LENGTH
            proper = set()
            for number, start_1, strand_1 in first:
                for other, start_2, strand_2 in second:
                    if number != other or strand_1 == strand_2:
                        continue
                    left, right = (start_1, start_2) if strand_1 == "+" else (start_2, start_1)
                    if right >= left:
                        proper.add((number, left, right + READ_LENGTH - left, strand_1))
            if source >= 0:
                assert (int(source), start, length, strand) in proper, (run, i)
            else:
                assert proper and all(number >= n_transcripts for number, *_rest in proper), (run, i)
                assert length in {p[2] for p in proper}
            pairs += 1
            lengths.append(length)
            forward_first += strand == "+"
    assert pairs == sum(len(simulated["libraries"][run]["source"])
                        for run, *_rest, layout, _n in generator.LIBRARIES if layout == "PAIRED")
    assert 0.48 < forward_first / pairs < 0.52
    assert 248 < np.mean(lengths) < 252 and 23 < np.std(lengths) < 27
    assert min(lengths) >= 100
    assert 0.0005 < mismatched / bases < 0.003
    assert 0.03 < off_target / sum(len(lib["source"]) for lib in simulated["libraries"].values()) < 0.05


def test_the_truth_table_counts_the_fragments_of_each_gene(generator, simulated):
    rows = [line.split("\t") for line in (DATA / "truth.tsv").read_text().splitlines()]
    header, rows = rows[0], rows[1:]
    for run, sample, *_rest in generator.LIBRARIES:
        source = simulated["libraries"][run]["source"]
        gene = np.array([t["gene"] for t in simulated["transcripts"]])[source[source >= 0]]
        assert [int(row[header.index(sample)]) for row in rows] == np.bincount(gene, minlength=len(rows)).tolist()


def test_the_fragment_counts_show_the_planted_fold_changes(generator):
    rows = [line.split("\t") for line in (DATA / "truth.tsv").read_text().splitlines()]
    header, rows = rows[0], rows[1:]
    paired = {sample: condition for _run, sample, condition, layout, _n in generator.LIBRARIES if layout == "PAIRED"}
    depth = {s: sum(int(row[header.index(s)]) for row in rows) for s in paired}

    def log2_ratio(row):
        mean = {c: np.mean([int(row[header.index(s)]) / depth[s] for s in paired if paired[s] == c])
                for c in ("treated", "control")}
        return np.log2(mean["treated"] / mean["control"])

    by_role = collections.defaultdict(list)
    for row in rows:
        if row[2] != "silent":
            by_role[row[2]].append(log2_ratio(row))
        else:
            assert max(int(v) for v in row[5:]) < 10
    assert len(by_role["up"]) == 10 and len(by_role["down"]) == 10
    assert all(1.2 < v < 2.8 for v in by_role["up"]) and all(-2.8 < v < -1.2 for v in by_role["down"])
    assert abs(np.mean(by_role["up"]) - 2) < 0.3 and abs(np.mean(by_role["down"]) + 2) < 0.3
    assert np.median(np.abs(by_role["background"])) < 0.4
