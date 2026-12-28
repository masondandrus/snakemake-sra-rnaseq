#!/usr/bin/env python3
"""Write the simulated study with planted truth, or the study without effects.

The study has 48 animals: two sexes, two treatments and a bimodal score with a
declared high and low group, six animals in each of the eight cells. Sixteen
litters of three animals lie whole within one treatment. The counts carry no
litter effect; the column is there for a check of the design.

Counts of 2,000 genes are negative binomial, with a dispersion per gene and an
unequal size per library. Every effect is on the log2 scale:

  treatment_up, treatment_down   a treatment effect, the same at every score
  slope_up, slope_down           a slope on the score, the same in both treatments
  slope_diff_pos, slope_diff_neg a slope in treated animals and none in controls;
                                 the treatment effect is zero at the mean score
                                 and has opposite signs at a high and a low score
  sex_up, sex_down               an effect of female against male
  latent_only                    a shared factor and no effect of the design
  nuisance                       a tissue signature that eight treated libraries
                                 carry; nine genes are the choroid plexus panel
  outlier_marker                 a shift in one control library; three genes are
                                 the blood panel
  zero_in_control                one gene with no count in any control
  no_effect                      genes named as a set, without any effect
  background                     every other gene

Three latent factors make modules. Factor 1 drives slope_diff_pos, factor 2
slope_diff_neg and factor 3 latent_only. In the study the noise of each factor
is made orthogonal to sex, treatment, score and treatment by score, so that it
does not move the estimates of the planted effects.

The study without effects (--null) has the same animals, gene sets and
columns. No gene depends on sex, treatment or score. The three factors are
plain noise, eight libraries carry the tissue signature, one in each cell, and
there is no outlier library and no gene at zero in one group.

A committed folder holds samples.tsv, counts.tsv.gz, gene_sets.tsv,
truth_genes.tsv, truth_samples.tsv and config.yaml. `--workdir` writes a
working directory for the workflow, which starts at salmon output.

The random stream is numpy's RandomState, which numpy keeps unchanged between
versions. The gzip file has a modification time of zero.
"""

import argparse
import gzip
import io
import pathlib
import sys

import numpy as np

SEED = 20261228
NULL_SEED = 20261229
N_GENES = 2000
PER_CELL = 6
LITTER_SIZE = 3
SCORE_CENTER = 20.0
SCORE_GAP = 10.0
SCORE_SD = 1.5

TREATMENT_LFC = 1.0
SLOPE = 0.10
SLOPE_DIFFERENCE = 0.16
SEX_LFC = 1.0
OUTLIER_SHIFT = 3.5
FACTOR_SD = 0.4

CHOROID_PLEXUS = ["Ttr", "Folr1", "Prlr", "Kl", "Clic6", "Kcnj13", "Enpp2", "Slc4a5", "Otx2"]
BLOOD = ["Hba-a1", "Hbb-bs", "Alas2"]
SETS = [
    ("treatment_up", 30), ("treatment_down", 30),
    ("slope_up", 30), ("slope_down", 30),
    ("slope_diff_pos", 60), ("slope_diff_neg", 60),
    ("sex_up", 20), ("sex_down", 20),
    ("latent_only", 60),
    ("nuisance", 40), ("outlier_marker", 30),
    ("zero_in_control", 1),
    ("no_effect", 60),
]
FACTOR_OF = {"slope_diff_pos": 0, "slope_diff_neg": 1, "latent_only": 2}
GENE_COLUMNS = ["log2_treatment_at_mean_score", "log2_slope_control", "log2_slope_treated",
                "log2_slope_difference", "log2_female_vs_male", "nuisance_loading",
                "outlier_loading"]


def simulate_samples(rs):
    """One entry per animal, in an order that says nothing about its cell."""
    cells = [(sex, treatment, group) for treatment in ("control", "treated")
             for sex in ("F", "M") for group in ("low", "high") for _ in range(PER_CELL)]
    sex = np.array([c[0] for c in cells])
    treatment = np.array([c[1] for c in cells])
    group = np.array([c[2] for c in cells])
    n = len(cells)

    score = SCORE_CENTER + np.where(group == "high", 0.5, -0.5) * SCORE_GAP + rs.normal(0, SCORE_SD, n)
    for level in ("control", "treated"):
        arm = treatment == level
        score[arm] += SCORE_CENTER - score[arm].mean()
    score = np.round(score, 3)

    litter = np.empty(n, dtype=object)
    number = 0
    for level in ("control", "treated"):
        arm = rs.permutation(np.flatnonzero(treatment == level))
        for start in range(0, len(arm), LITTER_SIZE):
            number += 1
            litter[arm[start:start + LITTER_SIZE]] = f"L{number:02d}"

    order = rs.permutation(n)
    return {"sex": sex[order], "treatment": treatment[order], "score_group": group[order],
            "score": score[order], "litter": litter[order]}


def simulate(seed=None, null=False):
    rs = np.random.RandomState(seed if seed is not None else (NULL_SEED if null else SEED))
    effects = 0.0 if null else 1.0
    animals = simulate_samples(rs)
    n = len(animals["sex"])
    names = [f"S{i + 1:02d}" for i in range(n)]
    treated = (animals["treatment"] == "treated").astype(float)
    female = (animals["sex"] == "F").astype(float)
    score = animals["score"] - animals["score"].mean()

    gene_set = np.repeat([s for s, _ in SETS] + ["background"],
                         [k for _, k in SETS] + [N_GENES - sum(k for _, k in SETS)])
    member = {name: np.flatnonzero(gene_set == name) for name, _ in SETS}
    symbols = np.array([f"Sim{g:04d}" for g in range(N_GENES)], dtype=object)
    symbols[member["nuisance"][:len(CHOROID_PLEXUS)]] = CHOROID_PLEXUS
    symbols[member["outlier_marker"][:len(BLOOD)]] = BLOOD

    base = rs.normal(7.5, 1.8, N_GENES)
    planted = gene_set != "background"
    base[planted] = rs.uniform(7.0, 10.0, planted.sum())
    base[member["nuisance"]] = rs.uniform(5.0, 7.0, len(member["nuisance"]))
    base[member["outlier_marker"]] = rs.uniform(5.0, 7.0, len(member["outlier_marker"]))
    base[member["zero_in_control"]] = 6.0
    base = np.round(base, 4)
    dispersion = np.round(0.03 * np.exp(rs.normal(0, 0.4, N_GENES)) + 1.0 / 2.0 ** np.maximum(base, 1.0), 6)

    truth = {column: np.zeros(N_GENES) for column in GENE_COLUMNS}

    def sizes(name, size):
        """Effects between 0.7 and 1.3 times `size`, one per gene of the set."""
        return effects * np.round(size * rs.uniform(0.7, 1.3, len(member[name])), 4)

    truth["log2_treatment_at_mean_score"][member["treatment_up"]] = sizes("treatment_up", TREATMENT_LFC)
    truth["log2_treatment_at_mean_score"][member["treatment_down"]] = sizes("treatment_down", -TREATMENT_LFC)
    for name, sign in (("slope_up", 1), ("slope_down", -1)):
        both = sizes(name, sign * SLOPE)
        truth["log2_slope_control"][member[name]] = both
        truth["log2_slope_treated"][member[name]] = both
    truth["log2_female_vs_male"][member["sex_up"]] = sizes("sex_up", SEX_LFC)
    truth["log2_female_vs_male"][member["sex_down"]] = sizes("sex_down", -SEX_LFC)

    loading = np.zeros((N_GENES, 3))
    for name, k in FACTOR_OF.items():
        loading[member[name], k] = np.round(rs.uniform(0.7, 1.3, len(member[name])), 4)
    difference = effects * SLOPE_DIFFERENCE * np.array([1.0, -1.0, 0.0])
    truth["log2_slope_treated"] += loading @ difference
    truth["log2_slope_difference"] = truth["log2_slope_treated"] - truth["log2_slope_control"]

    noise = rs.normal(0, FACTOR_SD, (n, 3))
    if not null:
        model = np.column_stack([np.ones(n), female, treated, score, treated * score])
        noise = noise - model @ np.linalg.lstsq(model, noise, rcond=None)[0]
    noise = np.round(noise, 4)

    contamination = np.round(rs.uniform(0.0, 0.4, n), 4)
    carriers = []
    for level in (["control", "treated"] if null else ["treated"]):
        for sex in ("F", "M"):
            for group in ("low", "high"):
                cell = np.flatnonzero((animals["treatment"] == level) & (animals["sex"] == sex)
                                      & (animals["score_group"] == group))
                carriers += list(rs.permutation(cell)[:1 if null else 2])
    carriers = np.array(sorted(carriers))
    contamination[carriers] = np.round(rs.uniform(2.5, 5.0, len(carriers)), 4)
    truth["nuisance_loading"][member["nuisance"]] = np.round(rs.uniform(0.8, 1.2, len(member["nuisance"])), 4)

    outlier = np.zeros(n)
    outlier[rs.permutation(np.flatnonzero(treated == 0))[0]] = effects
    truth["outlier_loading"][member["outlier_marker"]] = effects * np.round(
        OUTLIER_SHIFT * rs.uniform(0.8, 1.2, len(member["outlier_marker"])), 4)

    library = np.round(np.exp(rs.normal(0, 0.35, n)), 4)
    eta = (base[:, None]
           + np.outer(truth["log2_treatment_at_mean_score"], treated)
           + np.outer(truth["log2_slope_control"], score * (1 - treated))
           + np.outer(truth["log2_slope_treated"], score * treated)
           + np.outer(truth["log2_female_vs_male"], female)
           + loading @ noise.T
           + np.outer(truth["nuisance_loading"], contamination)
           + np.outer(truth["outlier_loading"], outlier))
    mu = 2.0 ** eta * library
    size = 1.0 / dispersion[:, None]
    counts = rs.negative_binomial(np.broadcast_to(size, mu.shape), size / (size + mu))
    if not null:
        counts[np.ix_(member["zero_in_control"], np.flatnonzero(treated == 0))] = 0

    animals["trait_score"] = np.round(50 + effects * 0.5 * treated * score + rs.normal(0, 1, n), 3)
    animals["trait_sex"] = np.round(10 + effects * 2.0 * female + rs.normal(0, 1, n), 3)

    return {
        "null": null, "names": names, "runs": [f"SRR95{int(null)}{i + 1:05d}" for i in range(n)],
        "animals": animals, "genes": [f"ENSMUSG{g + 1:011d}" for g in range(N_GENES)],
        "symbols": symbols, "gene_set": gene_set, "base": base, "dispersion": dispersion,
        "truth": truth, "loading": loading, "counts": counts, "library": library, "noise": noise,
        "contamination": contamination, "carrier": np.isin(np.arange(n), carriers), "outlier": outlier == 1,
    }


def table(header, rows):
    return ("\n".join("\t".join(str(v) for v in row) for row in [header, *rows]) + "\n").encode()


def gzip_bytes(data):
    buffer = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buffer, compresslevel=9, mtime=0) as fh:
        fh.write(data)
    return buffer.getvalue()


def files(study):
    """File name -> content, for every generated file of the fixture."""
    names, animals, truth = study["names"], study["animals"], study["truth"]
    out = {}
    columns = ["sex", "treatment", "score", "score_group", "litter", "trait_score", "trait_sex"]
    out["samples.tsv"] = table(
        ["run", "sample", *columns, "library_layout"],
        [[study["runs"][i], names[i], *(animals[c][i] for c in columns), "SINGLE"] for i in range(len(names))])
    out["counts.tsv.gz"] = gzip_bytes(table(
        ["gene_id", *names], [[gene, *row] for gene, row in zip(study["genes"], study["counts"].tolist())]))
    out["gene_sets.tsv"] = table(
        ["collection", "gene_set", "gene_symbol"],
        [["planted", s.upper(), symbol] for symbol, s in zip(study["symbols"], study["gene_set"])
         if s not in ("background", "zero_in_control")])
    out["truth_genes.tsv"] = table(
        ["gene_id", "gene_symbol", "gene_set", "log2_base_mean", "dispersion", *GENE_COLUMNS,
         "factor", "factor_loading", "zero_in_control"],
        [[study["genes"][g], study["symbols"][g], study["gene_set"][g],
          f"{study['base'][g]:g}", f"{study['dispersion'][g]:g}",
          *(f"{round(truth[c][g], 6) + 0.0:g}" for c in GENE_COLUMNS),
          FACTOR_OF.get(study["gene_set"][g], -1) + 1, f"{study['loading'][g].sum():g}",
          str(study["gene_set"][g] == "zero_in_control" and not study["null"]).lower()]
         for g in range(N_GENES)])
    out["truth_samples.tsv"] = table(
        ["sample", "library_factor", "noise_factor_1", "noise_factor_2", "noise_factor_3",
         "contamination", "carrier", "outlier"],
        [[names[i], f"{study['library'][i]:g}", *(f"{v + 0.0:g}" for v in study["noise"][i]),
          f"{study['contamination'][i]:g}", str(study["carrier"][i]).lower(), str(study["outlier"][i]).lower()]
         for i in range(len(names))])
    return out


def write(outdir, study):
    outdir = pathlib.Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for name, content in files(study).items():
        (outdir / name).write_bytes(content)


def write_workdir(workdir, fixture):
    """A working directory for the workflow, from the committed files in `fixture`."""
    import pandas as pd
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
    from make_fixture import write_quantification

    workdir, fixture = pathlib.Path(workdir), pathlib.Path(fixture)
    (workdir / "config").mkdir(parents=True, exist_ok=True)
    for name in ("samples.tsv", "gene_sets.tsv", "config.yaml"):
        (workdir / "config" / name).write_bytes((fixture / name).read_bytes())
    sheet = pd.read_csv(fixture / "samples.tsv", sep="\t", dtype=str)
    counts = pd.read_csv(fixture / "counts.tsv.gz", sep="\t", index_col="gene_id")
    genes = pd.read_csv(fixture / "truth_genes.tsv", sep="\t")
    libraries = [(run, i, counts[sample].to_numpy())
                 for i, (run, sample) in enumerate(zip(sheet["run"], sheet["sample"]))]
    write_quantification(workdir, libraries, list(counts.index), list(genes["gene_symbol"]),
                         ["protein_coding"] * len(counts))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--null", action="store_true", help="the study without planted effects")
    ap.add_argument("--seed", type=int, help="another seed than the one of the committed files")
    target = ap.add_mutually_exclusive_group(required=True)
    target.add_argument("--out", help="folder to write the fixture files into")
    target.add_argument("--workdir", help="folder to write a working directory into, from the committed files")
    args = ap.parse_args()
    if args.workdir:
        if args.seed is not None:
            ap.error("--workdir reads the committed files, so it takes no --seed")
        here = pathlib.Path(__file__).resolve().parent
        write_workdir(args.workdir, here.parent / "sim_null" if args.null else here)
        print(f"working directory written to {args.workdir}")
    else:
        write(args.out, simulate(args.seed, args.null))
        print(f"fixture written to {args.out}")
