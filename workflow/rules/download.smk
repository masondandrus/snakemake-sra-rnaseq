"""Retrieval of raw reads from SRA and of the reference transcriptome.

Each download holds one unit of the `sra_download` resource and each
conversion one unit of `fastq_scratch`. Cap them on the command line, for
example `--resources sra_download=3 fastq_scratch=3`, to bound the disk that
waiting archives and uncompressed reads occupy.

fasterq-dump is run through prefetch first: prefetch is resumable and far more
reliable over long transfers than streaming fasterq-dump directly, which is the
usual cause of silent truncation on large studies.
"""


# One download of a reference file. A transfer that breaks off or stalls resumes
# where it stopped, because Snakemake deletes the output of a failed job and its
# own retries start from zero. The codes are curl's for a failed connection (7),
# a partial file (18), a timeout (28), a failed handshake (35), an empty reply
# (52), send and receive errors (55, 56) and a broken HTTP/2 stream (92). A
# server that cannot resume (33) gets a new start. Any other error ends the job.
FETCH = r"""
    : > {log}
    for try in $(seq 1 20); do
        status=0
        curl -fsSL --connect-timeout 30 --speed-limit 1000 --speed-time 60 \
            -C - {params.url:q} -o {output} 2>> {log} || status=$?
        case "$status" in
            0) gzip -t {output} 2>> {log}; exit ;;
            33) rm -f {output} ;;
            7|18|28|35|52|55|56|92) ;;
            *) exit "$status" ;;
        esac
        echo "attempt $try ended with curl status $status" >> {log}
        sleep $((try < 10 ? try : 10))
    done
    exit "$status"
    """


rule prefetch:
    output:
        temp(directory("resources/sra/{run}")),
    log:
        "logs/prefetch/{run}.log",
    params:
        max_size=config["sra"]["max_size"],
    conda:
        "../envs/sra-tools.yaml"
    benchmark:
        "benchmarks/prefetch/{run}.tsv"
    retries: 3
    threads: 1
    resources:
        runtime=120,
        sra_download=1,
    shell:
        "prefetch {wildcards.run} "
        "--max-size {params.max_size} "
        "--output-directory resources/sra "
        "> {log} 2>&1"


rule fasterq_dump_pe:
    wildcard_constraints:
        run=constrain(PE_RUNS),
    input:
        "resources/sra/{run}",
    output:
        r1=temp("results/fastq/{run}_1.fastq.gz"),
        r2=temp("results/fastq/{run}_2.fastq.gz"),
    log:
        "logs/fasterq_dump/{run}.log",
    benchmark:
        "benchmarks/fasterq_dump/{run}.tsv"
    conda:
        "../envs/sra-tools.yaml"
    threads: 6
    resources:
        runtime=120,
        fastq_scratch=1,
    shell:
        """
        (
        mkdir -p results/scratch && tmp=$(mktemp -d -p results/scratch)
        fasterq-dump "{input}" \
            --split-3 \
            --threads {threads} \
            --temp "$tmp" \
            --outdir "$tmp"
        pigz -p {threads} -c "$tmp/{wildcards.run}_1.fastq" > {output.r1}
        pigz -p {threads} -c "$tmp/{wildcards.run}_2.fastq" > {output.r2}
        if [ -s "$tmp/{wildcards.run}.fastq" ]; then
            echo "reads without a mate, not used: $(( $(wc -l < "$tmp/{wildcards.run}.fastq") / 4 ))"
        fi
        rm -rf "$tmp"
        ) > {log} 2>&1
        """


rule fasterq_dump_se:
    wildcard_constraints:
        run=constrain(SE_RUNS),
    input:
        "resources/sra/{run}",
    output:
        temp("results/fastq/{run}.fastq.gz"),
    log:
        "logs/fasterq_dump/{run}.log",
    benchmark:
        "benchmarks/fasterq_dump/{run}.tsv"
    conda:
        "../envs/sra-tools.yaml"
    threads: 6
    resources:
        runtime=120,
        fastq_scratch=1,
    shell:
        """
        (
        mkdir -p results/scratch && tmp=$(mktemp -d -p results/scratch)
        fasterq-dump "{input}" \
            --split-3 \
            --threads {threads} \
            --temp "$tmp" \
            --outdir "$tmp"
        pigz -p {threads} -c "$tmp/{wildcards.run}.fastq" > {output}
        rm -rf "$tmp"
        ) > {log} 2>&1
        """


rule get_transcriptome:
    output:
        "resources/reference/transcriptome.fa.gz",
    log:
        "logs/reference/transcriptome.log",
    params:
        url=config["reference"]["transcriptome_url"],
    conda:
        "../envs/base.yaml"
    retries: 3
    shell:
        FETCH


rule get_genome:
    """Decoy sequence for selective alignment (Srivastava et al. 2020)."""
    output:
        "resources/reference/genome.fa.gz",
    log:
        "logs/reference/genome.log",
    params:
        url=config["reference"]["genome_url"],
    conda:
        "../envs/base.yaml"
    retries: 3
    shell:
        FETCH
