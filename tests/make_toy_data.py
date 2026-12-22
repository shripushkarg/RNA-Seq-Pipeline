#!/usr/bin/env python
"""Simulate a tiny genome and paired reads so the whole workflow runs in minutes.

60 two-exon genes, 2 conditions x 2 replicates. Genes G01-G10 are 6x higher in 'B'.
"""
import gzip
import random
import sys
from pathlib import Path

GENES, EXON, READ, FRAG = 60, 400, 75, 200
COMP = str.maketrans("ACGT", "TGCA")


def main(out):
    rng = random.Random(7)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    genome, gtf, transcripts = [], [], []
    pos = 0

    def add(n):
        nonlocal pos
        s = "".join(rng.choices("ACGT", k=n))
        genome.append(s)
        pos += n
        return s

    for g in range(1, GENES + 1):
        add(500)
        gid = f"G{g:02d}"
        e1s = pos + 1
        e1 = add(EXON)
        e1e = pos
        genome.append("GT"); pos += 2
        add(196)
        genome.append("AG"); pos += 2
        e2s = pos + 1
        e2 = add(EXON)
        e2e = pos
        tag = f'gene_id "{gid}"; transcript_id "{gid}.1"; gene_name "Gene{g:02d}";'
        gtf.append(f"chr1\ttoy\tgene\t{e1s}\t{e2e}\t.\t+\t.\t{tag}")
        for s, e in ((e1s, e1e), (e2s, e2e)):
            gtf.append(f"chr1\ttoy\texon\t{s}\t{e}\t.\t+\t.\t{tag}")
        transcripts.append(e1 + e2)
    add(500)
    (out / "genome.fa").write_text(">chr1\n" + "".join(genome) + "\n")
    (out / "genes.gtf").write_text("\n".join(gtf) + "\n")
    (out / "sets.gmt").write_text(
        "UP_IN_B\tna\t" + "\t".join(f"Gene{i:02d}" for i in range(1, 11)) + "\n"
        "BACKGROUND\tna\t" + "\t".join(f"Gene{i:02d}" for i in range(20, 40)) + "\n")

    base = [rng.randint(60, 300) for _ in range(GENES)]
    rows = ["sample\tcondition\tr1\tr2"]
    for cond in "AB":
        for rep in (1, 2):
            name = f"{cond}{rep}"
            r1, r2 = out / f"{name}_R1.fastq.gz", out / f"{name}_R2.fastq.gz"
            rows.append(f"{name}\t{cond}\t{r1}\t{r2}")
            with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
                n = 0
                for i, tx in enumerate(transcripts):
                    mean = base[i] * (6 if cond == "B" and i < 10 else 1)
                    for _ in range(max(0, round(rng.gauss(mean, mean * 0.12)))):
                        s = rng.randrange(len(tx) - FRAG)
                        frag = tx[s:s + FRAG]
                        n += 1
                        f1.write(f"@{name}_{n}/1\n{frag[:READ]}\n+\n{'I' * READ}\n")
                        f2.write(f"@{name}_{n}/2\n{frag[-READ:].translate(COMP)[::-1]}\n+\n{'I' * READ}\n")
    (out / "samples.tsv").write_text("\n".join(rows) + "\n")
    (out / "config.yaml").write_text(f"""samples: {out}/samples.tsv
outdir: {out}/results
reference_condition: A
genome: {{fasta: {out}/genome.fa, gtf: {out}/genes.gtf}}
star: {{sjdb_overhang: 74, sa_index_nbases: 7}}
featurecounts: {{strandedness: 0}}
filter: {{min_count: 10, min_samples: 2}}
alpha: 0.05
gene_sets: {out}/sets.gmt
gene_set_min_size: 5
""")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "toy")
