"""Tests for file sniffing and manifest construction."""
from __future__ import annotations

import gzip

from app.core.ingest import build_manifest, sniff_file


def test_sniff_formats(tmp_path):
    fasta = tmp_path / "assembly.fasta"
    fasta.write_text(">c1 len=100\nACGTACGTACGT\n>c2\nGGGGCCCCAAAA\n", encoding="utf-8")
    assert sniff_file(fasta).kind == "fasta"
    assert sniff_file(fasta).n_records == 2

    fq = tmp_path / "reads.fastq.gz"
    with gzip.open(fq, "wt", encoding="utf-8") as fh:
        fh.write("@r1\nACGTACGT\n+\nIIIIIIII\n@r2\nTTTTAAAA\n+\nIIIIIIII\n")
    info = sniff_file(fq)
    assert info.kind == "fastq"
    assert info.compression == "gzip"
    assert info.n_records == 2

    vcf = tmp_path / "calls.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   "chr1\t100\t.\tA\tG\t50\tPASS\tDP=30\n", encoding="utf-8")
    vcf_info = sniff_file(vcf)
    assert vcf_info.kind == "vcf"
    assert vcf_info.n_records == 1

    counts = tmp_path / "counts.csv"
    counts.write_text("gene,s1,s2,s3\nG1,10,12,15\nG2,20,22,19\n", encoding="utf-8")
    mat = sniff_file(counts)
    assert mat.kind == "numeric_matrix"
    assert mat.header == ["gene", "s1", "s2", "s3"]


def test_build_manifest(tmp_path):
    p = tmp_path / "data.tsv"
    p.write_text("gene\tA_1\tA_2\nG1\t3\t4\nG2\t5\t6\n", encoding="utf-8")
    manifest = build_manifest(tmp_path, [("data.tsv", p)])
    assert manifest["n_files"] == 1
    assert manifest["files"][0]["sha256"]
    assert manifest["detected_kinds"] == ["numeric_matrix"]
