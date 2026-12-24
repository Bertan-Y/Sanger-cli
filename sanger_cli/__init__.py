"""sanger-cli: Sanger dizileme (.ab1) kalite kontrol, base recall, format dönüşümü ve NCBI BLAST aracı."""

__version__ = "3.0.0"

from .ab1_io import (
    FASTA_EXTENSIONS,
    AbifRecord,
    ab1_to_fasta,
    ab1_to_fastq,
    batch_ab1_to_fasta,
    batch_ab1_to_fastq,
    batch_fasta_to_fastq,
    fasta_to_fastq,
    read_ab1,
    write_updated_ab1,
)
from .qc import (
    QC_SUPPORTED_EXTENSIONS,
    QCThresholds,
    SampleQC,
    analyze_directory,
    analyze_fastq,
    analyze_files,
    evaluate_sample,
    format_qc_report,
)
from .recall import RecallParams, RecallResult, recall_ab1
from .blast_excel import BlastHit, blast_sequence, export_blast_excel, run_blast_batch
from .assemble import ConsensusResult, assemble_pair, batch_assemble, pair_reads
from .variant import (
    VariantCall,
    call_variants_from_file,
    export_variants_excel,
    export_variants_tsv,
    export_variants_vcf,
)
from .report import generate_html_report

__all__ = [
    "__version__",
    "FASTA_EXTENSIONS",
    "AbifRecord",
    "read_ab1",
    "write_updated_ab1",
    "ab1_to_fasta",
    "ab1_to_fastq",
    "fasta_to_fastq",
    "batch_ab1_to_fasta",
    "batch_ab1_to_fastq",
    "batch_fasta_to_fastq",
    "QC_SUPPORTED_EXTENSIONS",
    "QCThresholds",
    "SampleQC",
    "analyze_fastq",
    "analyze_files",
    "evaluate_sample",
    "analyze_directory",
    "format_qc_report",
    "RecallParams",
    "RecallResult",
    "recall_ab1",
    "BlastHit",
    "blast_sequence",
    "export_blast_excel",
    "run_blast_batch",
    "ConsensusResult",
    "pair_reads",
    "assemble_pair",
    "batch_assemble",
    "VariantCall",
    "call_variants_from_file",
    "export_variants_tsv",
    "export_variants_vcf",
    "export_variants_excel",
    "generate_html_report",
]
