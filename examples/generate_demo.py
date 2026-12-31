"""Generate realistic synthetic datasets for testing every BioLens workflow.

Usage:
    python -m examples.generate_demo [--kind multi|amplicon|rnaseq] [--outdir PATH]
"""
from __future__ import annotations

import argparse
import gzip
import random
from pathlib import Path

import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent
RNG = np.random.default_rng(20261230)


def _write_rnaseq(out: Path) -> None:
    genes = [f"GENE{i:04d}" for i in range(1, 601)]
    samples = ["ctrl_1", "ctrl_2", "ctrl_3", "treat_1", "treat_2", "treat_3"]
    depths = np.array([1.0, 1.12, 0.94, 1.35, 1.22, 1.41])
    base = RNG.gamma(shape=2.0, scale=45.0, size=len(genes))
    matrix = np.outer(base, depths) + RNG.poisson(2.0, size=(len(genes), len(samples)))
    # 30 up and 30 down regulated genes with strong, consistent effect
    fc = np.ones(len(genes))
    fc[:30] = 4.0 + RNG.uniform(0, 3, 30)
    fc[30:60] = 0.12 + RNG.uniform(0, 0.16, 30)
    matrix[:60, 3:] *= fc[:60, None]
    matrix = np.maximum(1, RNG.poisson(np.maximum(matrix, 0.1)))
    df = pd.DataFrame(matrix.astype(int), index=genes, columns=samples)
    df.index.name = "gene_id"
    df.to_csv(out / "rna_seq_counts.csv")
    pd.DataFrame({
        "sample_name": samples,
        "group": ["control"] * 3 + ["treated"] * 3,
        "batch": ["B1", "B2", "B1", "B2", "B1", "B2"],
    }).to_csv(out / "sample_metadata.csv", index=False)


def _write_amplicon(out: Path) -> None:
    asvs = [f"ASV_{i:04d}" for i in range(1, 121)]
    samples = ["healthy_1", "healthy_2", "healthy_3", "disease_1", "disease_2", "disease_3"]
    base = RNG.dirichlet(np.ones(len(asvs)) * 0.7, size=3)
    shifted = base.copy()
    shifted[:, :18] *= 5.5
    shifted[:, 40:55] *= 0.25
    shifted = shifted / shifted.sum(axis=1, keepdims=True)
    profiles = np.vstack([base, shifted])
    depths = np.array([18000, 21000, 16500, 19500, 22000, 17500])
    counts = np.array([RNG.multinomial(int(d), p) for d, p in zip(depths, profiles)]).T
    df = pd.DataFrame(counts, index=asvs, columns=samples)
    df.index.name = "asv_id"
    df.to_csv(out / "amplicon_16s_asv.csv")


def _write_vcf(out: Path) -> None:
    bases = "ACGT"
    transitions = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chr2,length=242193529>",
        "##contig=<ID=chr3,length=198295559>",
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">",
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1",
    ]
    for i in range(1, 321):
        chrom = f"chr{RNG.integers(1, 4)}"
        pos = int(RNG.integers(1000, 50_000_000))
        ref = bases[int(RNG.integers(0, 4))]
        if RNG.random() < 0.7:  # Ti/Tv ~2.3
            alts = [a for (r, a) in transitions if r == ref]
            alt = str(RNG.choice(alts)) if alts else "G"
        else:
            alt = str(RNG.choice([b for b in bases if b != ref]))
        kind = RNG.random()
        if kind < 0.05:
            alt = ref + "AC"
        elif kind < 0.09:
            ref = ref + "TG"
        qual = round(float(RNG.gamma(18, 2.2)), 2)
        flt = "PASS" if qual > 25 else "LowQual"
        dp = int(RNG.integers(12, 85))
        af = round(float(RNG.beta(1.2, 4.0)), 4)
        gt = "0/1" if af < 0.4 else ("1/1" if af > 0.8 else "0/0")
        lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t{qual}\t{flt}\tDP={dp};AF={af}\tGT\t{gt}")
    (out / "variants.vcf").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _random_seq(length: int, gc: float = 0.51) -> str:
    p = np.array([(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2])
    return "".join(RNG.choice(list("ACGT"), size=length, p=p))


def _write_fasta(out: Path) -> None:
    out_lines = []
    for i in range(1, 26):
        length = int(RNG.lognormal(mean=9.2, sigma=1.15)) + 400
        length = min(length, 180_000)
        out_lines.append(f">contig_{i:03d} len={length}")
        seq = _random_seq(length, gc=0.51 if i < 22 else 0.63)
        for start in range(0, len(seq), 70):
            out_lines.append(seq[start:start + 70])
    (out / "assembly.fasta").write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    # A second highly similar genome to exercise k-mer similarity
    second = [ln for ln in out_lines if not ln.startswith(">contig_025")]
    second = [ln.replace("contig_", "strainB_contig_") if ln.startswith(">") else ln
              for ln in second[:len(second) - 80]]
    (out / "isolate_B.fasta").write_text("\n".join(second) + "\n", encoding="utf-8")


def _write_fastq(out: Path) -> None:
    adapter = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
    reads = 2400
    with gzip.open(out / "reads_R1.fastq.gz", "wt", encoding="utf-8") as fh:
        for i in range(1, reads + 1):
            length = int(RNG.integers(90, 151))
            seq = list(_random_seq(length, gc=0.49))
            if i % 14 == 0:
                tail = adapter[:min(len(adapter), 18)]
                seq[-len(tail):] = list(tail)
            if i % 97 == 0:
                seq[20:25] = list("NNNNN")
            qual = np.clip(RNG.normal(36 - 0.03 * np.arange(length), 2.2), 2, 40).astype(int)
            qstr = "".join(chr(q + 33) for q in qual)
            fh.write(f"@SIM:1:FCX:1:15:{1000+i} 1:N:0:ATCACG\n{''.join(seq)}\n+\n{qstr}\n")


def ensure_demo_data(kind: str = "multi", outdir: Path | None = None) -> Path:
    """Generate (once) synthetic demo files and return the directory."""
    out = Path(outdir) if outdir else (BASE_DIR / "data" if kind == "multi" else BASE_DIR / f"data_{kind}")
    out.mkdir(parents=True, exist_ok=True)
    if kind == "amplicon":
        _write_amplicon(out)
    elif kind == "rnaseq":
        _write_rnaseq(out)
    else:
        _write_rnaseq(out)
        _write_vcf(out)
        _write_fasta(out)
        _write_fastq(out)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate BioLens demo datasets")
    parser.add_argument("--kind", choices=["multi", "amplicon", "rnaseq"], default="multi")
    parser.add_argument("--outdir", type=Path, default=None)
    args = parser.parse_args()
    path = ensure_demo_data(args.kind, args.outdir)
    print(f"Generated {args.kind} demo data in {path}")
    for f in sorted(path.iterdir()):
        print(f"  {f.name:28s} {f.stat().st_size:>10,} bytes")


if __name__ == "__main__":
    main()
