#!/usr/bin/env python3
"""Fetch region-matched cis-eQTL genes and write a normalised gene list.

The point of this step is narrow: for one brain region, which genes have a
credible cis-eQTL? That list becomes one axis of the convergence table. It is
not a colocalisation analysis and makes no claim that the eQTL and any GWAS
signal share a causal variant — see docs/convergence.md.

Sources
-------
ratgtex : RatGTEx (ratgtex.org), outbred HS rats, brain regions NAcc, IL, PL,
          OFC, LHb, pVTA, RMTg, BLA plus non-brain tissues. Region-matched to
          the addiction literature, which is why it is the default here.
gtex    : GTEx v8+ human tissues, via a bulk signif-pairs file.
file    : a local TSV you supply. Use this for any resource not covered above,
          or to pin an exact version for a published analysis.

Every run writes a provenance JSON next to the output recording the source URL,
retrieval date, and row counts, so a convergence table can be traced back to
the exact resource version that produced it.
"""

from __future__ import annotations

import argparse
import datetime
import gzip
import io
import json
import re
import pathlib
import sys

import pandas as pd

# RatGTEx v3 (rn7). The "conditionally independent cis-eQTLs" table covers all
# tissues in one file with a `tissue` column, which is cheaper than pulling
# per-tissue files. Verified against https://ratgtex.org/download/v3/
RATGTEX_INDEP = "https://ratgtex.org/data/v3/eqtl/eqtls_indep.v3_rn7.txt"

# GTEx Portal API v2 (https://gtexportal.org/api/v2/redoc). The base URL and
# tissue ID vocabulary are documented; the eGene path below is the expected one
# but has NOT been verified against a live response, so it is overridable and
# the code fails loudly with the actual payload if the schema is not what it
# expects. Set annotation eqtl.url to a bulk eGene file to bypass the API.
GTEX_API = "https://gtexportal.org/api/v2"
GTEX_EGENE_PATH = "/association/egene"
RATGTEX_TOP = "https://ratgtex.org/data/v3/eqtl/top_assoc.v3_rn7.txt"
RATGTEX_TISSUES = {
    "NAcc": "nucleus accumbens core",
    "IL": "infralimbic cortex",
    "PL": "prelimbic cortex",
    "OFC": "orbitofrontal cortex",
    "LHb": "lateral habenula",
    "pVTA": "posterior ventral tegmental area",
    "RMTg": "rostromedial tegmental nucleus",
    "BLA": "basolateral amygdala",
    "IC": "agranular insular cortex",
    "Brain": "brain hemisphere",
    "Adipose": "adipose",
    "Eye": "eye",
    "Liver": "liver",
}


SOURCE_SPECIES = {"ratgtex": "Rattus norvegicus", "gtex": "Homo sapiens"}


def resolve_species(source: str, declared: str | None) -> str:
    """Species of the resource. GTEx and RatGTEx fix it; a file must declare it."""
    fixed = SOURCE_SPECIES.get(source)
    if fixed is None:
        if not declared:
            sys.exit(
                "An eqtl axis with source: file needs a species on the axis entry, "
                'for example species: "Rattus norvegicus".'
            )
        return declared
    if declared and declared != fixed:
        sys.exit(
            f"The axis declares species '{declared}', but source '{source}' "
            f"provides {fixed} eQTLs. Correct the axis entry."
        )
    return fixed


def http_get(url: str) -> bytes:
    try:
        import requests
    except ImportError:
        sys.exit("requests is not installed.\n    pip install requests")
    r = requests.get(url, timeout=300)
    r.raise_for_status()
    return r.content


def read_table(raw: bytes, url: str):
    buf = io.BytesIO(raw)
    if url.endswith(".gz"):
        buf = io.BytesIO(gzip.decompress(raw))
    return pd.read_csv(buf, sep="\t", low_memory=False)


def pick(df, *candidates):
    """Return the first column present, or None. Column names drift between
    resource versions; failing loudly beats silently using the wrong one."""
    for c in candidates:
        if c in df.columns:
            return c
    return None


def select_rows(df, statistic, qval, pvalue, q_names, p_names, where):
    """Filter a table on its q-value or its p-value column.

    Returns the rows kept, the column that holds the statistic (or None), and
    a record of what was done. A p-value is never filtered at the q-value
    threshold: a table that holds p-values only stops the run until the axis
    entry says which rule to apply.
    """
    q_col, p_col = pick(df, *q_names), pick(df, *p_names)
    if statistic is None:
        if q_col is not None:
            statistic = "qvalue"
        elif p_col is not None:
            sys.exit(
                f"{where} has no q-value column. It holds p-values in '{p_col}'.\n"
                f"Columns found: {list(df.columns)}\n"
                "A p-value is not filtered at the q-value threshold. Add one of these to the axis entry:\n"
                "  statistic: pvalue   with a pvalue threshold, to filter on that column\n"
                "  statistic: none     to take every gene that the table lists"
            )
        else:
            statistic = "none"
    if statistic == "qvalue":
        if q_col is None:
            sys.exit(f"The axis asks for a q-value filter, but {where} has no q-value column. "
                     f"Columns found: {list(df.columns)}")
        kept = df[df[q_col].astype(float) <= qval]
        return kept, q_col, {"statistic": "qvalue", "statistic_column": q_col, "threshold": qval}
    if statistic == "pvalue":
        if p_col is None:
            sys.exit(f"The axis asks for a p-value filter, but {where} has no p-value column. "
                     f"Columns found: {list(df.columns)}")
        if pvalue is None:
            sys.exit("An eqtl axis with statistic: pvalue needs a pvalue threshold on the axis entry.")
        kept = df[df[p_col].astype(float) <= pvalue]
        return kept, p_col, {"statistic": "pvalue", "statistic_column": p_col, "threshold": pvalue}
    column = q_col if q_col is not None else p_col
    carried = "qvalue" if q_col is not None else ("pvalue" if p_col is not None else None)
    return df, column, {"statistic": "none", "statistic_column": column, "threshold": None,
                        "carried": carried}


def gene_table(rows, gene_col, column, record, var_col):
    """One row per gene with the strongest association, and the statistic
    under a name that says what it is."""
    out = pd.DataFrame({"gene_id": rows[gene_col].astype(str).str.replace(r"\.\d+$", "", regex=True)})
    kind = record["statistic"] if record["statistic"] != "none" else record.get("carried")
    name = {"qvalue": "eqtl_qval", "pvalue": "eqtl_pval"}.get(kind)
    if name:
        out[name] = rows[column].astype(float).to_numpy()
        out = out.assign(eqtl_variant=rows[var_col].astype(str).to_numpy() if var_col else "")
        out = out.sort_values(name, kind="stable")
    else:
        out = out.assign(eqtl_variant=rows[var_col].astype(str).to_numpy() if var_col else "")
    out = out.drop_duplicates("gene_id", keep="first")
    out.attrs["record"] = record
    return out


RATGTEX_Q = ("qval", "qvalue")
RATGTEX_P = ("pval_beta", "pval_perm", "pval_nominal")


def from_ratgtex(region: str, qval: float, url: str | None, statistic=None, pvalue=None):
    if region not in RATGTEX_TISSUES:
        sys.exit(
            f"'{region}' is not a RatGTEx tissue. Available:\n  "
            + "\n  ".join(f"{k:8s} {v}" for k, v in RATGTEX_TISSUES.items())
        )
    src = url or RATGTEX_INDEP
    df = read_table(http_get(src), src)

    tissue_col = pick(df, "tissue", "Tissue")
    gene_col = pick(df, "gene_id", "gene", "phenotype_id")
    var_col = pick(df, "variant_id", "variant", "top_variant_id")

    if tissue_col is None or gene_col is None:
        sys.exit(
            f"Unexpected RatGTEx schema. Columns found: {list(df.columns)}\n"
            "The file layout has probably changed; set annotation.eqtl.url or "
            "switch to source: file."
        )

    sub = df[df[tissue_col] == region].copy()
    if sub.empty:
        sys.exit(f"No rows for tissue '{region}' in {src}")

    sub, column, record = select_rows(sub, statistic, qval, pvalue, RATGTEX_Q, RATGTEX_P, src)
    return gene_table(sub, gene_col, column, record, var_col), src


def resource_release(source: str, url: str | None, reported=None) -> str:
    """The release of the eQTL resource, for the provenance file.

    RatGTEx names its release in the address. The GTEx service returns a
    dataset identifier with every record; the request does not choose it, so
    the value is whatever the service served on the day of the download.
    """
    if source == "file" or (url and source == "gtex"):
        return "table supplied by the user"
    if source == "ratgtex":
        found = re.search(r"\.(v\d+_rn\d+)\.", url or RATGTEX_INDEP)
        return found.group(1) if found else "not named in the address"
    reported = sorted({str(v) for v in (reported or []) if str(v) not in ("", "nan", "None")})
    return ", ".join(reported) if reported else "not reported by the service"


def from_gtex_api(region: str, qval: float, statistic=None, pvalue=None):
    """Page the GTEx v2 eGene endpoint for one tissue."""
    import requests

    rows, page, url = [], 0, GTEX_API + GTEX_EGENE_PATH
    while True:
        r = requests.get(
            url,
            params={"tissueSiteDetailId": region, "page": page, "itemsPerPage": 10000},
            headers={"Accept": "application/json"},
            timeout=300,
        )
        if r.status_code != 200:
            sys.exit(
                f"GTEx API returned {r.status_code} for {url}\n"
                f"tissue: {region}\n"
                f"body: {r.text[:400]}\n\n"
                "The service may have moved the eGene endpoint. Give the new\n"
                "address in the axis's url, or set source: file with a\n"
                "downloaded GTEx eGene table."
            )
        payload = r.json()
        chunk = payload.get("data", payload if isinstance(payload, list) else [])
        if not chunk:
            break
        rows.extend(chunk)
        paging = payload.get("paging_info") or {}
        if page + 1 >= int(paging.get("numberOfPages", page + 1)):
            break
        page += 1

    if not rows:
        sys.exit(f"GTEx returned no eGenes for tissue '{region}'.")

    df = pd.DataFrame(rows)
    gene_col = pick(df, "gencodeId", "geneId", "gene_id")
    if gene_col is None:
        sys.exit(
            f"Unexpected GTEx schema. Keys found: {list(df.columns)[:20]}\n"
            "Set source: file with a downloaded eGene table instead."
        )
    reported = list(df["datasetId"].unique()) if "datasetId" in df.columns else []
    df, column, record = select_rows(df, statistic, qval, pvalue, ("qValue", "qval"),
                                     ("empiricalPValue", "pValue"), "The GTEx eGene service")
    out = gene_table(df, gene_col, column, record, pick(df, "variantId", "variant_id"))
    out.attrs["reported_release"] = reported
    return out, GTEX_API + GTEX_EGENE_PATH


def from_gtex(region: str, qval: float, url: str | None, statistic=None, pvalue=None):
    if not url:
        return from_gtex_api(region, qval, statistic, pvalue)
    df = read_table(http_get(url), url)
    gene_col = pick(df, "gene_id", "phenotype_id", "gene")
    var_col = pick(df, "variant_id", "variant")
    if gene_col is None:
        sys.exit(f"No gene column in {url}. Columns: {list(df.columns)}")
    df, column, record = select_rows(df, statistic, qval, pvalue, ("qval", "qvalue"),
                                     ("pval_beta", "pval_perm", "pval_nominal"), url)
    return gene_table(df, gene_col, column, record, var_col), url


def from_file(path: str, qval: float, statistic=None, pvalue=None):
    """A table with gene_id and, optionally, eqtl_qval or eqtl_pval and
    eqtl_variant. A table with neither statistic is taken as a list of genes."""
    if not path:
        sys.exit("An eqtl axis with source: file needs a url entry holding the path of the table.")
    df = pd.read_csv(path, sep="\t", dtype={"gene_id": str})
    if "gene_id" not in df.columns:
        sys.exit(f"{path} must have a gene_id column. Found: {list(df.columns)}")
    df, column, record = select_rows(df, statistic, qval, pvalue, ("eqtl_qval",), ("eqtl_pval",), path)
    return gene_table(df, "gene_id", column, record, pick(df, "eqtl_variant")), path


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--axis", default="eQTL", help="axis name used to prefix columns")
    ap.add_argument("--source", default="gtex", choices=["ratgtex", "gtex", "file"])
    ap.add_argument("--region", required=True, help="tissue/region code, e.g. NAcc")
    ap.add_argument("--qval", type=float, default=0.05, help="threshold for a q-value column")
    ap.add_argument("--statistic", default=None, choices=["qvalue", "pvalue", "none"],
                    help="which column to filter on; by default the q-value column, and the "
                         "run stops when the table holds p-values only")
    ap.add_argument("--pvalue", type=float, default=None,
                    help="threshold for statistic: pvalue")
    ap.add_argument("--url", default=None, help="override or local path for source: file")
    ap.add_argument("--species", default=None,
                    help="species declared on the axis entry; required for source: file")
    ap.add_argument("--out", required=True)
    ap.add_argument("--provenance", required=True)
    args = ap.parse_args()

    species = resolve_species(args.source, args.species)

    if args.source == "ratgtex":
        table, src = from_ratgtex(args.region, args.qval, args.url, args.statistic, args.pvalue)
    elif args.source == "gtex":
        table, src = from_gtex(args.region, args.qval, args.url, args.statistic, args.pvalue)
    else:
        table, src = from_file(args.url, args.qval, args.statistic, args.pvalue)

    record = table.attrs["record"]
    release = resource_release(args.source, args.url, table.attrs.get("reported_release"))
    table = table.rename(columns={
        "eqtl_qval": f"{args.axis}_qval",
        "eqtl_pval": f"{args.axis}_pval",
        "eqtl_variant": f"{args.axis}_variant",
    })

    out = pathlib.Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(out, sep="\t", index=False)

    prov = {
        "name": args.axis,
        "type": "eqtl",
        "species": species,
        "key": "gene_id",
        "skipped": False,
        "retrieved_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "source": args.source,
        "url": src,
        "release": release,
        "region": args.region,
        "statistic": record["statistic"],
        "statistic_column": record["statistic_column"],
        "threshold": record["threshold"],
        "n_genes": int(len(table)),
    }
    pathlib.Path(args.provenance).write_text(json.dumps(prov, indent=2))

    print(f"{len(table)} eQTL genes for region {args.region} -> {out}")
    if record["statistic"] == "none":
        print("no filter applied: every gene that the table lists is on the axis")
    else:
        print(f"filter: {record['statistic_column']} <= {record['threshold']} ({record['statistic']})")
    print(f"resource species: {species}")


if __name__ == "__main__":
    main()
