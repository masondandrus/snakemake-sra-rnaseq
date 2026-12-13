#!/usr/bin/env python3
"""Write the read-level fixture: a mini transcriptome, a mini genome, reads for
seven libraries, a sample sheet, gene sets and the planted truth.

The transcriptome holds 100 genes with GENCODE-style headers; 25 genes have a
second transcript that skips one exon. The genome holds the exons of every
gene, with introns between them and spacer between genes, on two contigs.

Six libraries are paired-end, three control and three treated; a fourth
control library is single-end. Fragments come from either strand, so the
paired libraries are unstranded with inward-facing mates (salmon type IU) and
the single-end library is unstranded (salmon type U). Fragment lengths follow
a normal distribution with mean 250 and standard deviation 25. Four percent
of the fragments of each library come from the spacer between genes, which
only the genome holds.

Ten genes are planted four-fold up in the treated libraries and ten four-fold
down. Four genes have counts near zero, one gene has the biotype rRNA and two
have mitochondrial symbols. The fragment count of each gene and library is
negative binomial; truth.tsv records the planted fold change and the number
of fragments that each library holds per gene.

The random stream is numpy's RandomState, which numpy keeps unchanged between
versions. Every gzip file is written with a modification time of zero.
"""

import argparse
import gzip
import io
import pathlib

import numpy as np

SEED = 20261212
N_GENES = 100
N_TWO_TRANSCRIPTS = 25
N_PLANTED = 10
PLANTED_LOG2FC = 2.0
READ_LENGTH = 75
FRAGMENT_MEAN = 250
FRAGMENT_SD = 25
GENOMIC_SHARE = 0.04
ISOFORM_SHARE = (0.5, 0.8)
QUALITIES = np.frombuffer(b"F:,", dtype=np.uint8)
ERROR_RATE = np.array([0.0005, 0.005, 0.08])
BASES = np.frombuffer(b"ACGT", dtype=np.uint8)

LIBRARIES = [
    ("SRR9100001", "ctl_1", "control", "PAIRED", 3400),
    ("SRR9100002", "ctl_2", "control", "PAIRED", 3000),
    ("SRR9100003", "ctl_3", "control", "PAIRED", 3700),
    ("SRR9100004", "trt_1", "treated", "PAIRED", 3200),
    ("SRR9100005", "trt_2", "treated", "PAIRED", 3600),
    ("SRR9100006", "trt_3", "treated", "PAIRED", 3300),
    ("SRR9100007", "ctl_4", "control", "SINGLE", 2000),
]


def random_sequence(rs, length, gc):
    p = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return rs.choice(4, size=length, p=p).astype(np.uint8)


def reverse_complement(codes):
    return (3 - codes)[::-1]


def build_reference(rs):
    """Genes with exons, transcripts, and two contigs that hold them."""
    two = set(rs.choice(N_GENES, size=N_TWO_TRANSCRIPTS, replace=False).tolist())
    genes, transcripts, contigs, off_target = [], [], [[], []], []
    for g in range(N_GENES):
        gc = rs.uniform(0.40, 0.60)
        n_exons = 3 if g in two else int(rs.randint(2, 5))
        total = int(rs.randint(900 if g in two else 600, 2001))
        if g in two:
            skipped = int(rs.randint(150, 301))
            rest = total - skipped
            first = int(rs.randint(200, rest - 199))
            lengths = [first, skipped, rest - first]
        else:
            cuts = np.sort(rs.choice(np.arange(1, total // 150), size=n_exons - 1, replace=False)) * 150
            lengths = np.diff(np.concatenate([[0], cuts, [total]])).tolist()
        exons = [random_sequence(rs, int(n), gc) for n in lengths]
        introns = [random_sequence(rs, int(rs.randint(100, 251)), 0.42) for _ in exons[1:]]
        spacer = random_sequence(rs, int(rs.randint(400, 701)), 0.42)

        number = g + 1
        gene_id = f"ENSMUSG{99000000 + number:011d}"
        symbol = f"Mini{number:03d}"
        genes.append({"gene_id": gene_id, "version": 1 + g % 2, "symbol": symbol,
                      "biotype": "protein_coding", "transcripts": []})
        isoforms = [exons] + ([[exons[0], exons[2]]] if g in two else [])
        for i, parts in enumerate(isoforms, start=1):
            genes[g]["transcripts"].append(len(transcripts))
            transcripts.append({"tx_id": f"ENSMUST{99000000 + number * 10 + i:011d}",
                                "version": 1 + (g + i) % 3, "gene": g, "isoform": i,
                                "seq": np.concatenate(parts)})

        contig = contigs[g % 2]
        contig.append(spacer)
        off_target.append((g % 2, len(contig) - 1))
        for k, exon in enumerate(exons):
            contig.append(exon)
            if k < len(introns):
                contig.append(introns[k])
    for c in (0, 1):
        contigs[c].append(random_sequence(rs, 500, 0.42))
        off_target.append((c, len(contigs[c]) - 1))
    spacers = [contigs[c][k] for c, k in off_target]
    return genes, transcripts, [np.concatenate(c) for c in contigs], spacers


def assign_roles(rs, genes):
    """Planted, silent, ribosomal and mitochondrial genes, and expression weights."""
    order = rs.permutation(N_GENES)
    up, down = order[:N_PLANTED], order[N_PLANTED:2 * N_PLANTED]
    silent, ribosomal, mito = order[20:24], order[24], order[25:27]
    weight = np.clip(np.exp(rs.normal(0.0, 0.45, N_GENES)), 0.55, 3.0)
    weight[np.concatenate([up, down])] = rs.uniform(1.3, 2.4, 2 * N_PLANTED)
    weight[silent] = 0.04
    weight[ribosomal] = 3.0
    weight[mito] = 1.5
    log2fc = np.zeros(N_GENES)
    log2fc[up], log2fc[down] = PLANTED_LOG2FC, -PLANTED_LOG2FC
    genes[ribosomal]["biotype"] = "rRNA"
    for g in mito:
        genes[g]["symbol"] = "mt-" + genes[g]["symbol"]
    for g in range(N_GENES):
        role = ("up" if g in up else "down" if g in down else "silent" if g in silent
                else "ribosomal" if g == ribosomal else "mitochondrial" if g in mito else "background")
        genes[g].update(role=role, weight=weight[g], log2fc=log2fc[g])
    share = rs.uniform(*ISOFORM_SHARE, N_GENES)
    for g in range(N_GENES):
        genes[g]["first_isoform_share"] = share[g] if len(genes[g]["transcripts"]) == 2 else 1.0


def gene_counts(rs, genes, condition, n_fragments):
    """Negative binomial fragment counts with a dispersion that falls with the mean."""
    sign = 0.5 if condition == "treated" else -0.5
    rate = np.array([g["weight"] * 2.0 ** (sign * g["log2fc"]) for g in genes])
    mean = n_fragments * (1 - GENOMIC_SHARE) * rate / rate.sum()
    dispersion = 0.02 + 1.0 / np.maximum(mean, 5.0)
    size = 1.0 / dispersion
    return rs.negative_binomial(size, size / (size + mean))


def fragment_lengths(rs, n, longest):
    lengths = np.rint(rs.normal(FRAGMENT_MEAN, FRAGMENT_SD, n)).astype(int)
    return np.minimum(np.clip(lengths, READ_LENGTH + 25, None), longest)


def simulate_library(rs, genes, transcripts, spacers, condition, n_fragments):
    """Source, start, length and strand of every fragment, in shuffled order."""
    counts = gene_counts(rs, genes, condition, n_fragments)
    source = []
    for g, n in enumerate(counts):
        tx = genes[g]["transcripts"]
        first = rs.binomial(n, genes[g]["first_isoform_share"]) if len(tx) == 2 else n
        source += [tx[0]] * int(first) + [tx[-1]] * int(n - first)
    n_genomic = int(round(GENOMIC_SHARE * n_fragments))
    source += (-1 - rs.randint(0, len(spacers), n_genomic)).tolist()
    source = np.array(source)[rs.permutation(len(source))]
    template = [transcripts[s]["seq"] if s >= 0 else spacers[-1 - s] for s in source]
    longest = np.array([len(t) for t in template])
    length = fragment_lengths(rs, len(source), longest)
    start = np.floor(rs.random_sample(len(source)) * (longest - length + 1)).astype(int)
    reverse = rs.randint(0, 2, len(source)).astype(bool)
    return {"counts": counts, "source": source, "start": start, "length": length,
            "reverse": reverse, "template": template}


def reads_of(rs, library, paired):
    """Base codes and quality classes of the reads, with sequencing errors."""
    n = len(library["source"])
    mates = [np.empty((n, READ_LENGTH), dtype=np.uint8) for _ in range(2 if paired else 1)]
    for i in range(n):
        fragment = library["template"][i][library["start"][i]:library["start"][i] + library["length"][i]]
        if library["reverse"][i]:
            fragment = reverse_complement(fragment)
        mates[0][i] = fragment[:READ_LENGTH]
        if paired:
            mates[1][i] = reverse_complement(fragment)[:READ_LENGTH]
    position = np.arange(READ_LENGTH) / READ_LENGTH
    out = []
    for codes in mates:
        draw = rs.random_sample(codes.shape)
        low = 0.002 + 0.008 * position ** 2
        middle = low + 0.01 + 0.03 * position ** 2
        quality = np.where(draw < low, 2, np.where(draw < middle, 1, 0))
        error = rs.random_sample(codes.shape) < ERROR_RATE[quality]
        shift = rs.randint(1, 4, codes.shape)
        codes = np.where(error, (codes + shift) % 4, codes).astype(np.uint8)
        out.append((codes, quality, error))
    return out


def gzip_bytes(data):
    buffer = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buffer, compresslevel=9, mtime=0) as handle:
        handle.write(data)
    return buffer.getvalue()


def fastq_bytes(run, codes, quality):
    newline = np.full((len(codes), 1), ord("\n"), dtype=np.uint8)
    sequence = np.hstack([BASES[codes], newline]).tobytes().split(b"\n")
    qualities = np.hstack([QUALITIES[quality], newline]).tobytes().split(b"\n")
    lines = []
    for i in range(len(codes)):
        lines += [b"@%s.%d" % (run.encode(), i + 1),
                  sequence[i], b"+", qualities[i]]
    return b"\n".join(lines) + b"\n"


def fasta_bytes(records, width=60):
    lines = []
    for header, codes in records:
        text = BASES[codes].tobytes().decode()
        lines.append(">" + header)
        lines += [text[i:i + width] for i in range(0, len(text), width)]
    return ("\n".join(lines) + "\n").encode()


def gene_sets(rs, genes):
    """Two collections: the planted genes, and three sets of background genes."""
    by_role = {role: [g["symbol"] for g in genes if g["role"] == role] for role in ("up", "down", "background")}
    background = np.array(by_role["background"])
    rows = [("planted", "PLANTED_UP", s) for s in by_role["up"]]
    rows += [("planted", "PLANTED_DOWN", s) for s in by_role["down"]]
    for name in ("BACKGROUND_A", "BACKGROUND_B", "BACKGROUND_C"):
        rows += [("background", name, s) for s in sorted(rs.choice(background, size=12, replace=False).tolist())]
    return rows


def simulate(seed=SEED):
    """Everything the fixture holds, before it is written."""
    rs = np.random.RandomState(seed)
    genes, transcripts, contigs, spacers = build_reference(rs)
    assign_roles(rs, genes)
    sets = gene_sets(rs, genes)
    libraries = {}
    for run, _sample, condition, layout, n_fragments in LIBRARIES:
        library = simulate_library(rs, genes, transcripts, spacers, condition, n_fragments)
        library["reads"] = reads_of(rs, library, layout == "PAIRED")
        libraries[run] = library
    return {"genes": genes, "transcripts": transcripts, "contigs": contigs,
            "gene_sets": sets, "libraries": libraries}


def files(fixture):
    """Relative path -> content, for every file of the fixture."""
    genes, transcripts = fixture["genes"], fixture["transcripts"]
    out = {}
    records = []
    for t in transcripts:
        g = genes[t["gene"]]
        records.append((f"{t['tx_id']}.{t['version']}|{g['gene_id']}.{g['version']}|-|-|"
                        f"{g['symbol']}-20{t['isoform']}|{g['symbol']}|{len(t['seq'])}|{g['biotype']}|", t["seq"]))
    out["reference/transcriptome.fa.gz"] = gzip_bytes(fasta_bytes(records))
    contigs = [(f"chrMini{c + 1} {c + 1}", seq) for c, seq in enumerate(fixture["contigs"])]
    out["reference/genome.fa.gz"] = gzip_bytes(fasta_bytes(contigs))

    for run, _sample, _condition, layout, _n in LIBRARIES:
        reads = fixture["libraries"][run]["reads"]
        if layout == "PAIRED":
            for mate, (codes, quality, _error) in enumerate(reads, start=1):
                out[f"fastq/{run}_{mate}.fastq.gz"] = gzip_bytes(fastq_bytes(run, codes, quality))
        else:
            out[f"fastq/{run}.fastq.gz"] = gzip_bytes(fastq_bytes(run, reads[0][0], reads[0][1]))

    sheet = ["run\tsample\tcondition\tlibrary_layout"]
    sheet += [f"{run}\t{sample}\t{condition}\t{layout}" for run, sample, condition, layout, _n in LIBRARIES]
    out["samples.tsv"] = ("\n".join(sheet) + "\n").encode()

    sets = ["collection\tgene_set\tgene_symbol"] + ["\t".join(row) for row in fixture["gene_sets"]]
    out["gene_sets.tsv"] = ("\n".join(sets) + "\n").encode()

    samples = [sample for _run, sample, _condition, _layout, _n in LIBRARIES]
    truth = ["\t".join(["gene_id", "gene_symbol", "role", "n_transcripts", "planted_log2fc"] + samples)]
    for g, gene in enumerate(genes):
        counts = [str(int(fixture["libraries"][run]["counts"][g])) for run, *_ in LIBRARIES]
        truth.append("\t".join([gene["gene_id"], gene["symbol"], gene["role"], str(len(gene["transcripts"])),
                                f"{gene['log2fc']:g}"] + counts))
    out["truth.tsv"] = ("\n".join(truth) + "\n").encode()
    return out


def write(outdir, seed=SEED):
    outdir = pathlib.Path(outdir)
    fixture = simulate(seed)
    for name, content in files(fixture).items():
        path = outdir / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
    return fixture


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="directory to write the fixture into")
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()
    write(args.out, args.seed)
    total = sum(p.stat().st_size for p in pathlib.Path(args.out).rglob("*") if p.is_file())
    print(f"fixture written to {args.out}: {total} bytes")
