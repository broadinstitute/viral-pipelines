version 1.1

import "../tasks/tasks_assembly.wdl" as assembly
import "../tasks/tasks_metagenomics.wdl" as metagenomics

workflow label_reads_by_contig {
    meta {
        description: "Aligns a sample's reads to the assembled contigs that geNomad and/or VirNucPro classified, then labels each read with its contig's geNomad virus call and/or VirNucPro call. The per-read label TSVs feed join_read_classifications genomad_reads and vnp_reads. With neither classification input it only produces the reads-to-contigs BAM."
        author: "Broad Viral Genomics"
        email:  "viral-ngs@broadinstitute.org"
        allowNestedInputs: true
    }

    input {
        File    reads_bam
        File    contigs_fasta
        File?   genomad_virus_summary
        File?   virnucpro_contig_classifications
        String? sample_id

        Int     min_mapq = 5
        Float   min_identity = 90.0
        Float   min_query_cov = 80.0
    }

    parameter_meta {
        reads_bam: {
            description: "Unaligned reads BAM with read groups. Use the same reads given to Kraken2 and Centrifuger (e.g. the human-depleted BAM) so read IDs line up in join_read_classifications.",
            patterns: ["*.bam"],
            category: "required"
        }
        contigs_fasta: {
            description: "The exact contigs FASTA that geNomad and/or VirNucPro classified (e.g. the SPAdes assembly). Contig names must match the geNomad seq_name and VirNucPro ID values.",
            patterns: ["*.fasta", "*.fa", "*.fna"],
            category: "required"
        }
        genomad_virus_summary: {
            description: "geNomad virus summary for contigs_fasta (classify_genomad genomad_virus_summary_tsv). When set, geNomad read labels are produced.",
            patterns: ["*.tsv"],
            category: "common"
        }
        virnucpro_contig_classifications: {
            description: "VirNucPro contig classifications for contigs_fasta (classify_virnucpro virnucpro_contig_classifications_tsv). When set, VirNucPro read labels are produced.",
            patterns: ["*.tsv"],
            category: "common"
        }
        sample_id: {
            description: "Output filename prefix. Defaults to the reads_bam basename without .bam. Label rows carry no sample ID; join_read_classifications stamps its own.",
            category: "common"
        }
        min_mapq: {
            description: "Minimum mapping quality for the mapped_well flag in both label outputs. Not a filter.",
            category: "advanced"
        }
        min_identity: {
            description: "Minimum percent identity for the mapped_well flag, in percent units. Not a filter.",
            category: "advanced"
        }
        min_query_cov: {
            description: "Minimum percent query coverage for the mapped_well flag, in percent units. Not a filter.",
            category: "advanced"
        }
    }

    String out_basename = select_first([sample_id, basename(reads_bam, ".bam")])

    call assembly.align_reads as align_to_contigs {
        input:
            reads_unmapped_bam              = reads_bam,
            reference_fasta                 = contigs_fasta,
            skip_mark_dupes                 = true,
            read_count_downsample_threshold = 2000000000,
            sample_name                     = out_basename
    }

    if (defined(genomad_virus_summary)) {
        call metagenomics.genomad_label_reads_by_contig {
            input:
                aligned_bam   = align_to_contigs.aligned_bam,
                virus_summary = select_first([genomad_virus_summary]),
                out_basename  = out_basename,
                min_mapq      = min_mapq,
                min_identity  = min_identity,
                min_query_cov = min_query_cov
        }
    }

    if (defined(virnucpro_contig_classifications)) {
        call metagenomics.virnucpro_label_reads_by_contig {
            input:
                aligned_bam            = align_to_contigs.aligned_bam,
                contig_classifications = select_first([virnucpro_contig_classifications]),
                out_basename           = out_basename,
                min_mapq               = min_mapq,
                min_identity           = min_identity,
                min_query_cov          = min_query_cov
        }
    }

    output {
        File   reads_to_contigs_bam      = align_to_contigs.aligned_bam
        File   reads_to_contigs_bam_idx  = align_to_contigs.aligned_bam_idx
        File   reads_to_contigs_flagstat = align_to_contigs.aligned_bam_flagstat
        File?  genomad_read_labels       = genomad_label_reads_by_contig.read_labels
        Int?   genomad_reads_labeled     = genomad_label_reads_by_contig.reads_labeled
        File?  virnucpro_read_labels     = virnucpro_label_reads_by_contig.read_labels
        Int?   virnucpro_reads_labeled   = virnucpro_label_reads_by_contig.reads_labeled
        String align_viralngs_version    = align_to_contigs.viralngs_version
    }
}
