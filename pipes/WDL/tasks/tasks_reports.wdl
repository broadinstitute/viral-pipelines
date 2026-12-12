version 1.1

task alignment_metrics {
  meta {
      description: "Produce various standard metrics and coverage plots via Picard and Samtools for aligned BAM files."
  }

  input {
    File   aligned_bam
    File   ref_fasta
    File?  primers_bed
    String? amplicon_set
    Int?   min_coverage
    Int    max_amp_len=5000
    Int    max_amplicons=500

    Int    machine_mem_gb=16
    String docker = "broadinstitute/viral-ngs:3.0.31-core"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  String out_basename = basename(aligned_bam, ".bam")
  Int disk_size = 150

  command <<<
    set -e
    MEM_MB=$(free -m | head -2 | tail -1 | awk '{print $4}')
    MEM_MB=$(( MEM_MB > 2048 ? MEM_MB : 2048 ))  # Minimum 2GB heap
    XMX=$(echo "-Xmx"$MEM_MB"m")
    echo "Requesting $MEM_MB MB of RAM for Java"

    # requisite Picard fasta indexing
    python3<<CODE
    import shutil
    from viral_ngs.core import file as util_file
    with util_file.fastas_with_sanitized_ids("~{ref_fasta}", use_tmp=True) as sanitized_fastas:
        shutil.copyfile(sanitized_fastas[0], 'reference.fasta')
    CODE
    picard $XMX CreateSequenceDictionary -R reference.fasta

    if [ -s "~{ref_fasta}" ]; then
      # get Picard metrics and clean up the junky outputs
      picard $XMX CollectRawWgsMetrics \
        -R reference.fasta \
        -I "~{aligned_bam}" \
        -O picard_raw.raw_wgs_metrics.txt
      grep -v \# picard_raw.raw_wgs_metrics.txt | grep . | head -2 > picard_clean.raw_wgs_metrics.txt

      picard $XMX CollectAlignmentSummaryMetrics \
        -R reference.fasta \
        -I "~{aligned_bam}" \
        -O picard_raw.alignment_metrics.txt
      grep -v \# picard_raw.alignment_metrics.txt | grep . | head -4 > picard_clean.alignment_metrics.txt

      picard $XMX CollectInsertSizeMetrics \
        -I "~{aligned_bam}" \
        -O picard_raw.insert_size_metrics.txt \
        -H picard_raw.insert_size_metrics.pdf \
        --INCLUDE_DUPLICATES true
      grep -v \# picard_raw.insert_size_metrics.txt | grep . | head -2 > picard_clean.insert_size_metrics.txt
    else
      # ref_fasta is empty -> Picard will fail
      touch picard_clean.raw_wgs_metrics.txt picard_clean.alignment_metrics.txt picard_clean.insert_size_metrics.txt
    fi

    # prepend the sample name in order to facilitate tsv joining later
    SAMPLE=$(samtools view -H "~{aligned_bam}" | grep ^@RG | perl -lape 's/^@RG.*SM:(\S+).*$/$1/' | sort | uniq)
    echo -e "sample_sanitized\tbam" > prepend.txt
    echo -e "$SAMPLE\t~{out_basename}" >> prepend.txt
    paste prepend.txt picard_clean.raw_wgs_metrics.txt > "~{out_basename}".raw_wgs_metrics.txt
    echo -e "$SAMPLE\t~{out_basename}" >> prepend.txt
    echo -e "$SAMPLE\t~{out_basename}" >> prepend.txt
    paste prepend.txt picard_clean.alignment_metrics.txt > "~{out_basename}".alignment_metrics.txt
    echo -e "sample_sanitized\tbam" > prepend.txt
    echo -e "$SAMPLE\t~{out_basename}" >> prepend.txt
    paste prepend.txt picard_clean.insert_size_metrics.txt > "~{out_basename}".insert_size_metrics.txt

    touch "~{out_basename}".ampliconstats.txt "~{out_basename}".ampliconstats_parsed.txt
    echo -e "sample_sanitized\tbam\tamplicon_set\tamplicon_idx\tamplicon_left\tamplicon_right\tFREADS\tFDEPTH\tFPCOV\tFAMP" > "~{out_basename}.ampliconstats_parsed.txt"
    if [ -n "~{primers_bed}" ]; then
      # samtools ampliconstats
      cat "~{primers_bed}" | sort -k 1,1 -k 4,4 -t $'\t' > primers-sorted_for_samtools.bed
      set +e # there are just some weird bed files out there -- let them fail silently
      samtools ampliconstats -s -@ $(nproc) \
        ~{'-d ' + min_coverage} \
        ~{'-l ' + max_amp_len} \
        ~{'-a ' + max_amplicons} \
        -o "~{out_basename}".ampliconstats.txt primers-sorted_for_samtools.bed "~{aligned_bam}"

      # parse into our own tsv to facilitate tsv joining later
      if [ -n "~{default='' amplicon_set}" ]; then
        AMPLICON_SET="~{default='' amplicon_set}"
      else
        AMPLICON_SET=$(basename "~{primers_bed}" .bed)
      fi
      grep ^AMPLICON "~{out_basename}".ampliconstats.txt | cut -f 2- > AMPLICON
      grep ^FREADS "~{out_basename}".ampliconstats.txt | cut -f 3- | tr '\t' '\n' > FREADS; echo "" >> FREADS
      grep ^FDEPTH "~{out_basename}".ampliconstats.txt | cut -f 3- | tr '\t' '\n' > FDEPTH; echo "" >> FDEPTH
      grep ^FPCOV  "~{out_basename}".ampliconstats.txt | cut -f 3- | tr '\t' '\n' > FPCOV;  echo "" >> FPCOV
      grep ^FAMP   "~{out_basename}".ampliconstats.txt | cut -f 4 | tail +2 > FAMP
      for i in $(cut -f 1 AMPLICON); do echo -e "$SAMPLE\t~{out_basename}\t$AMPLICON_SET"; done > prepend.txt
      wc -l prepend.txt AMPLICON FREADS FDEPTH FPCOV FAMP
      paste prepend.txt AMPLICON FREADS FDEPTH FPCOV FAMP | grep '\S' >> "~{out_basename}.ampliconstats_parsed.txt"
    fi
  >>>

  output {
    File wgs_metrics         = "~{out_basename}.raw_wgs_metrics.txt"
    File alignment_metrics   = "~{out_basename}.alignment_metrics.txt"
    File insert_size_metrics = "~{out_basename}.insert_size_metrics.txt"
    File amplicon_stats      = "~{out_basename}.ampliconstats.txt"
    File amplicon_stats_parsed = "~{out_basename}.ampliconstats_parsed.txt"
  }

  runtime {
    docker: docker
    noAddress: no_address
    memory: "~{machine_mem_gb} GB"
    cpu: 4
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem3_ssd1_v2_x4"
  }
}

task plot_coverage {
  input {
    File    aligned_reads_bam
    String  sample_name

    Boolean skip_mark_dupes           = false
    Boolean plot_only_non_duplicates  = false
    Boolean bin_large_plots           = false
    String? binning_summary_statistic = "max" # max or min

    Int? plot_width_pixels            = 1100
    Int? plot_height_pixels           = 850
    Int? plot_pixels_per_inch         = 100

    Int? max_coverage_depth
    Int? base_q_threshold
    Int? mapping_q_threshold
    Int? read_length_threshold
    String? plotXLimits # of the form "min max" (ints, space between)
    String? plotYLimits # of the form "min max" (ints, space between)

    String  docker = "broadinstitute/viral-ngs:3.0.31-core"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  Int disk_size = 375
  
  command <<<
    set -ex -o pipefail

    # values pass through files, never spliced into this script, so they can't be parsed as code
    SAMPLE_NAME="$(< "~{write_lines([sample_name])}")"

    read_utils --version | tee VERSION

    samtools view -c ~{aligned_reads_bam} | tee reads_aligned
    if [ "$(cat reads_aligned)" != "0" ]; then
      samtools index -@ "$(nproc)" "~{aligned_reads_bam}"

      PLOT_DUPE_OPTION=""
      if [[ "~{skip_mark_dupes}" != "true" ]]; then
        PLOT_DUPE_OPTION="~{true='--plotOnlyNonDuplicates' false="" plot_only_non_duplicates}"
      fi

      BINNING_OPTION="~{true='--binLargePlots' false="" bin_large_plots}"

      # plot coverage
      reports plot_coverage \
        "~{aligned_reads_bam}" \
        "${SAMPLE_NAME}.coverage_plot.pdf" \
        --outSummary "${SAMPLE_NAME}.coverage_plot.txt" \
        --plotFormat pdf \
        --plotWidth 1100 \
        --plotHeight 850 \
        --plotDPI 100 \
        ~{"-m " + max_coverage_depth} \
        ~{"-q " + base_q_threshold} \
        ~{"-Q " + mapping_q_threshold} \
        ~{"-l " + read_length_threshold} \
        ~{"--plotXLimits " + plotXLimits} \
        ~{"--plotYLimits " + plotYLimits} \
        $PLOT_DUPE_OPTION \
        $BINNING_OPTION \
        --binningSummaryStatistic ~{binning_summary_statistic} \
        --plotTitle "${SAMPLE_NAME} coverage plot" \
        --loglevel=DEBUG

    else
      touch "${SAMPLE_NAME}.coverage_plot.pdf" "${SAMPLE_NAME}.coverage_plot.txt"
    fi

    # collect figures of merit
    set +o pipefail # grep will exit 1 if it fails to find the pattern
    samtools view -H ~{aligned_reads_bam} | perl -n -e'/^@SQ.*LN:(\d+)/ && print "$1\n"' |  python -c "import sys; print(sum(int(x) for x in sys.stdin))" | tee assembly_length
    # report only primary alignments 260=exclude unaligned reads and secondary mappings
    samtools view -h -F 260 ~{aligned_reads_bam} | samtools flagstat - | tee "${SAMPLE_NAME}.flagstat.txt"
    grep properly "${SAMPLE_NAME}.flagstat.txt" | cut -f 1 -d ' ' | tee read_pairs_aligned
    samtools view ~{aligned_reads_bam} | cut -f10 | tr -d '\n' | wc -c | tee bases_aligned
    python -c "print (float("$(cat bases_aligned)")/"$(cat assembly_length)") if "$(cat assembly_length)">0 else print(0)" > mean_coverage
  >>>

  output {
    File   coverage_plot      = "~{sample_name}.coverage_plot.pdf"
    File   coverage_tsv       = "~{sample_name}.coverage_plot.txt"
    Int    assembly_length    = read_int("assembly_length")
    Int    reads_aligned      = read_int("reads_aligned")
    Int    read_pairs_aligned = read_int("read_pairs_aligned")
    Float  bases_aligned      = read_float("bases_aligned")
    Float  mean_coverage      = read_float("mean_coverage")
    String viralngs_version   = read_string("VERSION")
  }

  runtime {
    docker: "${docker}"
    noAddress: no_address
    memory: "7 GB"
    cpu: 2
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd1_v2_x4"
  }
}

task merge_coverage_per_position {
  input {
    Array[File]+ coverage_tsvs
    File         ref_fasta

    String       out_report_name = "coverage_report.csv"
    Int          disk_size = 100
    String       docker = "quay.io/broadinstitute/py3-bio:0.1.22"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  command <<<
    set -e

    # file paths and names pass through files, never spliced into this script, so they can't be
    # parsed as code (coverage file names carry sample names, which come from BAM headers)
    python3<<'CODE'
    import os
    import pandas as pd
    from functools import reduce
    import Bio.SeqIO

    def wdl_lines(path):
        with open(path, 'rt') as inf:
            return [line.rstrip('\n') for line in inf if line.strip()]

    # get genome length
    genome_length = 0
    with open(wdl_lines("~{write_lines([ref_fasta])}")[0], 'rt') as inf:
      for seq in Bio.SeqIO.parse(inf, 'fasta'):
        genome_length += len(seq.seq.replace("-",""))

    # Loop through a list of file paths and read in each depth.tsv generated as part of assemble_refbased
    depths_dfs = []
    for in_tsv in wdl_lines("~{write_lines(coverage_tsvs)}"):
        sample_name = '.'.join(os.path.basename(in_tsv).split('.')[:-2])
        sample_depths_df = pd.read_csv(in_tsv, sep='\t', header=None
            ).rename(columns={0:'Ref',1:'Position',2:sample_name})
        depths_dfs.append(sample_depths_df)

    # Condense all depths into a single dataframe
    df_merged = reduce(lambda left,right:
        pd.merge(left,right,on=['Ref','Position'],how='outer'),
        depths_dfs)
    df_merged = df_merged.fillna(0)

    #Create dummy df that contains all positions along the genome
    dummy_df = pd.DataFrame([range(1,genome_length)]).T.rename(columns={0:'Position'})
    df_merged = df_merged.merge(dummy_df, on='Position', how='right').fillna(0)
    df_merged = df_merged.drop(['Ref'], axis=1)
    df_merged.to_csv(wdl_lines("~{write_lines([out_report_name])}")[0], index=False)
    CODE
  >>>

  output {
    File   coverage_multi_sample_per_position_csv  = out_report_name
  }

  runtime {
    docker: "${docker}"
    noAddress: no_address
    memory: "2 GB"
    cpu: 2
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd2_v2_x4"
  }
}

task coverage_report {
  input {
    Array[File]+ mapped_bams
    Array[File]  mapped_bam_idx = []  # optional.. speeds it up if you provide it, otherwise we auto-index
    String       out_report_name = "coverage_report.txt"

    String       docker = "broadinstitute/viral-ngs:3.0.31-core"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  Int disk_size = 375

  command <<<
    set -e
    reports --version | tee VERSION
    python3 << CODE
    from viral_ngs.core import samtools as samtools_module
    from viral_ngs import reports
    samtools = samtools_module.SamtoolsTool()
    in_bams = list([bam for bam in ["~{sep='", "' mapped_bams}"] if bam and not samtools.isEmpty(bam)])
    if in_bams:
      reports.coverage_only(in_bams, "~{out_report_name}")
    else:
      with open("~{out_report_name}", "w") as outf:
        outf.write('\t'.join(('sample', 'aln2self_cov_median', 'aln2self_cov_mean', 'aln2self_cov_mean_non0', 'aln2self_cov_1X', 'aln2self_cov_5X', 'aln2self_cov_20X', 'aln2self_cov_100X'))+'\n')
    CODE
  >>>

  output {
    File   coverage_report  = out_report_name
    String viralngs_version = read_string("VERSION")
  }

  runtime {
    docker: docker
    noAddress: no_address
    memory: "2 GB"
    cpu: 2
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd2_v2_x4"
  }
}

task assembly_bases {
    meta {
      description: "Count bases in a fasta file."
    }

    input {
      File   fasta
      String docker ="ubuntu"
    }

    # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
    # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
    Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

    Int disk_size = 50

    command <<<
        set -e
        grep -v '^>' "~{fasta}" | tr -d '\n' | wc -c | tee assembly_length
        grep -v '^>' "~{fasta}" | tr -d '\nNn' | wc -c | tee assembly_length_unambiguous
    >>>

    output {
        Int assembly_length             = read_int("assembly_length")
        Int assembly_length_unambiguous = read_int("assembly_length_unambiguous")
    }

    runtime {
        docker: docker
        noAddress: no_address
        memory: "1 GB"
        cpu: 1
        disks: "local-disk ~{disk_size} HDD"
        disk: "~{disk_size} GB" # TES
        dx_instance_type: "mem1_ssd1_v2_x2"
    }
}

task fastqc {
  input {
    File   reads_bam

    String docker = "broadinstitute/viral-ngs:3.0.31-core"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  parameter_meta {
    reads_bam:{ 
    description: "Input reads in BAM format.",
    category: "required"
    }

  }

  String   reads_basename=basename(reads_bam, ".bam")
  Int disk_size = 375

  command <<<
    set -ex -o pipefail
    reports --version | tee VERSION
    reports fastqc ~{reads_bam} ~{reads_basename}_fastqc.html --out_zip ~{reads_basename}_fastqc.zip
  >>>

  output {
    File   fastqc_html      = "~{reads_basename}_fastqc.html"
    File   fastqc_zip       = "~{reads_basename}_fastqc.zip"
    String viralngs_version = read_string("VERSION")
  }

  runtime {
    memory: "2 GB"
    cpu: 1
    docker: "${docker}"
    noAddress: no_address
    disks: "local-disk ~{disk_size} SSD"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd1_v2_x2"
  }
}

task align_and_count {
  input {
    File   reads_bam
    File   ref_db
    Int    topNHits = 3

    Int?   cpu
    Int?   machine_mem_gb
    String docker = "broadinstitute/viral-ngs:3.0.31-core"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  String  reads_basename=basename(reads_bam, ".bam")
  String  ref_basename=basename(ref_db, ".fasta")
  Int disk_size = ceil((3 * size(reads_bam, "GB") + 2 * size(ref_db, "GB") + 150) / 375.0) * 375

  # Autoscale CPU based on input size: 4 CPUs for small inputs, up to 96 CPUs for larger inputs
  # Linear scaling: 4 + (input_GB / 15) * 60, capped at 96, rounded to nearest multiple of 4
  # NOTE: Previously capped at 16 due to minimap2_idxstats bottleneck (broadinstitute/viral-core#145), fixed in viral-core 2.5.12
  Float        cpu_unclamped = 4.0 + (size(reads_bam, "GB") / 15.0) * 60.0
  Int          cpu_actual = select_first([cpu, floor(((if cpu_unclamped > 96.0 then 96.0 else cpu_unclamped) + 2.0) / 4.0) * 4])
  # Memory scales with CPU at 2x ratio (default), or use override
  Int          machine_mem_gb_actual = select_first([machine_mem_gb, cpu_actual * 2])

  parameter_meta {
    reads_bam: {
      description: "Unaligned reads in BAM format",
      pattern: ["*.bam"],
      category: "required"
    }
    ref_db: {
      description: "Reference genome in FASTA format",
      pattern: ["*.FASTA"],
      category: "required"
    }
  }
  command <<<
    set -ex -o pipefail

    read_utils --version | tee VERSION

    ln -s "~{reads_bam}" "~{reads_basename}.bam"
    read_utils minimap2_idxstats \
      "~{reads_basename}.bam" \
      "~{ref_db}" \
      "~{reads_basename}.count.~{ref_basename}.txt.unsorted" \
      --loglevel=DEBUG

    sort -b -r -n -k3 "~{reads_basename}.count.~{ref_basename}.txt.unsorted" > "~{reads_basename}.count.~{ref_basename}.txt"
    head -n ~{topNHits} "~{reads_basename}.count.~{ref_basename}.txt" > "~{reads_basename}.count.~{ref_basename}.top_~{topNHits}_hits.txt"
    TOP_HIT="$(head -1 '~{reads_basename}.count.~{ref_basename}.txt' | cut -f 1 | sed 's/\*/\\*/' | tee '~{reads_basename}.count.~{ref_basename}.top.txt')"

    TOTAL_COUNT_OF_TOP_HIT=$(grep -E "^($TOP_HIT)" "~{reads_basename}.count.~{ref_basename}.txt" | cut -f3 | tee TOTAL_COUNT_OF_TOP_HIT)
    TOTAL_COUNT_OF_LESSER_HITS=$((grep -vE "^(\*|$TOP_HIT)" "~{reads_basename}.count.~{ref_basename}.txt" || echo "0" ) | cut -f3 | awk '{s+=$1} END {print s+0}' | tee TOTAL_COUNT_OF_LESSER_HITS)
    echo $TOTAL_COUNT_OF_TOP_HIT | tee TOTAL_COUNT_OF_TOP_HIT
    echo $TOTAL_COUNT_OF_LESSER_HITS | tee TOTAL_COUNT_OF_LESSER_HITS

    if [ $TOTAL_COUNT_OF_LESSER_HITS -ne 0 -o $TOTAL_COUNT_OF_TOP_HIT -ne 0 ]; then
      PCT_MAPPING_TO_LESSER_HITS=$( awk "BEGIN {printf \"%.3f\n\", 100 * $TOTAL_COUNT_OF_LESSER_HITS / ($TOTAL_COUNT_OF_LESSER_HITS + $TOTAL_COUNT_OF_TOP_HIT)}" | tee '~{reads_basename}.count.~{ref_basename}.pct_lesser_hits_of_mapped.txt' )
    else
      echo "PCT_MAPPING_TO_LESSER_HITS cannot be calculated: there were no hits to any sequence"
      PCT_MAPPING_TO_LESSER_HITS=$( echo "null" | tee '~{reads_basename}.count.~{ref_basename}.pct_lesser_hits_of_mapped.txt')
    fi

    TOTAL_READS_IN_INPUT=$(samtools view -c "~{reads_basename}.bam")
    echo $TOTAL_READS_IN_INPUT | tee TOTAL_READS_IN_INPUT
    if [ $TOTAL_READS_IN_INPUT -eq 0 ]; then
      echo "no reads in input bam"
      PCT_OF_INPUT_READS_MAPPED=$(echo "0" | tee "~{reads_basename}.count.~{ref_basename}.pct_total_reads_mapped.txt")
      echo "PCT_TOP_HIT_OF_TOTAL_READS cannot be calculated: there were no mapping hits, or no reads"
      PCT_TOP_HIT_OF_TOTAL_READS=$( echo "null" | tee '~{reads_basename}.count.~{ref_basename}.pct_top_hit_of_total_reads.txt')
    else
      PCT_OF_INPUT_READS_MAPPED=$( awk "BEGIN {printf \"%.3f\n\", 100 * ($TOTAL_COUNT_OF_LESSER_HITS + $TOTAL_COUNT_OF_TOP_HIT) / $TOTAL_READS_IN_INPUT}" | tee '~{reads_basename}.count.~{ref_basename}.pct_total_reads_mapped.txt' )

      if [ $TOTAL_COUNT_OF_TOP_HIT -ne 0 ]; then
        PCT_TOP_HIT_OF_TOTAL_READS=$( awk "BEGIN {printf \"%.3f\n\", 100 * $TOTAL_COUNT_OF_TOP_HIT / $TOTAL_READS_IN_INPUT}" | tee '~{reads_basename}.count.~{ref_basename}.pct_top_hit_of_total_reads.txt' )
      else
        echo "PCT_TOP_HIT_OF_TOTAL_READS cannot be calculated: there were no mapping hits, or no reads"
        PCT_TOP_HIT_OF_TOTAL_READS=$( echo "null" | tee '~{reads_basename}.count.~{ref_basename}.pct_top_hit_of_total_reads.txt')
      fi
    fi

    cat /proc/uptime | cut -f 1 -d ' ' > UPTIME_SEC
    cat /proc/loadavg | cut -f 3 -d ' ' > LOAD_15M
    set +o pipefail
    { if [ -f /sys/fs/cgroup/memory.peak ]; then cat /sys/fs/cgroup/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.peak ]; then cat /sys/fs/cgroup/memory/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.max_usage_in_bytes ]; then cat /sys/fs/cgroup/memory/memory.max_usage_in_bytes; else echo "0"; fi; } > MEM_BYTES
  >>>

  output {
    File   report           = "~{reads_basename}.count.~{ref_basename}.txt"
    
    File   report_top_hits  = "~{reads_basename}.count.~{ref_basename}.top_~{topNHits}_hits.txt"
    String top_hit_id       = read_string("~{reads_basename}.count.~{ref_basename}.top.txt")

    Int    reads_total          = read_int("TOTAL_READS_IN_INPUT")
    Int    reads_mapped_top_hit = read_int("TOTAL_COUNT_OF_TOP_HIT")
    Int    reads_mapped         = read_int("TOTAL_COUNT_OF_LESSER_HITS") + read_int("TOTAL_COUNT_OF_TOP_HIT")

    String pct_total_reads_mapped     = read_string('~{reads_basename}.count.~{ref_basename}.pct_total_reads_mapped.txt')
    String pct_top_hit_of_total_reads = read_string('~{reads_basename}.count.~{ref_basename}.pct_top_hit_of_total_reads.txt')
    String pct_lesser_hits_of_mapped  = read_string('~{reads_basename}.count.~{ref_basename}.pct_lesser_hits_of_mapped.txt')

    Int    max_ram_gb       = ceil(read_float("MEM_BYTES")/1000000000)
    Int    runtime_sec      = ceil(read_float("UPTIME_SEC"))
    Int    cpu_load_15min   = ceil(read_float("LOAD_15M"))
    String viralngs_version = read_string("VERSION")
  }

  runtime {
    memory: "~{machine_mem_gb_actual} GB"
    cpu:    cpu_actual
    docker: docker
    noAddress: no_address
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd1_v2_x4"
  }
}

task align_and_count_summary {
  input {
    Array[File]+ counts_txt

    String       output_prefix = "count_summary"

    String       docker = "broadinstitute/viral-ngs:3.0.31-core"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  Int disk_size = 100

  command <<<
    set -ex -o pipefail

    reports --version | tee VERSION
    reports aggregate_alignment_counts ~{sep=' ' counts_txt} "~{output_prefix}".tsv --loglevel=DEBUG
  >>>

  output {
    File   count_summary    = "~{output_prefix}.tsv"
    String viralngs_version = read_string("VERSION")
  }

  runtime {
    memory: "7 GB"
    cpu: 8
    docker: docker
    noAddress: no_address
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd1_v2_x2"
  }
}

task aggregate_metagenomics_reports {
  input {
    Array[File]+ kraken_summary_reports 
    String       aggregate_taxon_heading_space_separated  = "Viruses"
    String       aggregate_taxlevel_focus                 = "species"
    Int          aggregate_top_N_hits                     = 5

    String       docker = "broadinstitute/viral-ngs:3.0.31-classify"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  parameter_meta {
    aggregate_taxon_heading_space_separated: { description: "The taxonomic heading to analyze. More than one can be specified." }
    aggregate_taxlevel_focus:                { description: "species,genus,family,order,class,phylum,kingdom,superkingdom" }
    aggregate_top_N_hits:                    { description: "only include the top N hits from a given sample in the aggregate report" }
  }

  String       aggregate_taxon_heading = sub(aggregate_taxon_heading_space_separated, " ", "_") # replace spaces with underscores for use in filename
  Int disk_size = 50

  command <<<
    set -ex -o pipefail

    metagenomics --version | tee VERSION
    metagenomics taxlevel_summary \
      ~{sep=' ' kraken_summary_reports} \
      --csvOut aggregate_taxa_summary_~{aggregate_taxon_heading}_by_~{aggregate_taxlevel_focus}_top_~{aggregate_top_N_hits}_by_sample.csv \
      --noHist \
      --taxHeading ~{aggregate_taxon_heading_space_separated} \
      --taxlevelFocus ~{aggregate_taxlevel_focus} \
      --zeroFill --includeRoot --topN ~{aggregate_top_N_hits} \
      --loglevel=DEBUG
  >>>

  output {
    File   krakenuniq_aggregate_taxlevel_summary = "aggregate_taxa_summary_~{aggregate_taxon_heading}_by_~{aggregate_taxlevel_focus}_top_~{aggregate_top_N_hits}_by_sample.csv"
    String viralngs_version                      = read_string("VERSION")
  }

  runtime {
    docker: docker
    noAddress: no_address
    memory: "3 GB"
    cpu: 1
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd2_v2_x2"
    preemptible: 0
  }
}

task MultiQC {
  input {
    Array[File]    input_files

    String?        title
    String?        comment
    String?        file_name
    String         out_dir       = "./multiqc-output"
    String?        template
    String?        tag
    String?        ignore_analysis_files
    String?        ignore_sample_names
    File?          sample_names
    Array[String]? exclude_modules
    Array[String]? module_to_use
    String?        output_data_format
    Boolean        force         = false
    Boolean        full_names    = false
    Boolean        data_dir      = false
    Boolean        no_data_dir   = false
    Boolean        zip_data_dir  = false
    Boolean        export        = false
    Boolean        flat          = false
    Boolean        interactive   = true
    Boolean        lint          = false
    Boolean        pdf           = false
    Boolean        megaQC_upload = false # Upload generated report to MegaQC if MegaQC options are found
    File?          config  # directory
    String?        config_yaml

    String         docker = "quay.io/biocontainers/multiqc:1.35--pyhdfd78af_2"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  parameter_meta {
    output_data_format: { description: "[tsv|yaml|json] default:tsv" }
  }

  # get the basename in all wdl use the filename specified (sans ".html" extension, if specified)
  String report_filename = if (defined(file_name)) then basename(select_first([file_name]), ".html") else "multiqc"
  Int disk_size = 375

  command <<<
      set -ex -o pipefail

      # file paths pass through a file, never spliced into this script, so they can't be parsed as code
      cat "~{write_lines(input_files)}" > input-filenames.txt
      echo "" >> input-filenames.txt

      # title and comment pass through files, never spliced into this script, so they can't be parsed as code
      MULTIQC_TEXT_ARGS=()
      TITLE_FILE="~{write_lines(select_all([title]))}"
      if ~{defined(title)}; then
        MULTIQC_TEXT_ARGS+=(--title "$(< "$TITLE_FILE")")
      fi
      COMMENT_FILE="~{write_lines(select_all([comment]))}"
      if ~{defined(comment)}; then
        MULTIQC_TEXT_ARGS+=(--comment "$(< "$COMMENT_FILE")")
      fi

      # Run MultiQC but allow it to fail (it crashes with exit 1 on empty/invalid zip files)
      set +e
      multiqc \
      --file-list input-filenames.txt \
      --outdir "~{out_dir}" \
      ~{true="--force" false="" force} \
      ~{true="--fullnames" false="" full_names} \
      "${MULTIQC_TEXT_ARGS[@]}" \
      ~{"--filename " + file_name} \
      ~{"--template " + template} \
      ~{"--tag " + tag} \
      ~{"--ignore " + ignore_analysis_files} \
      ~{"--ignore-samples" + ignore_sample_names} \
      ~{"--sample-names " + sample_names} \
      ~{true="--exclude " false="" defined(exclude_modules)}~{sep=' --exclude ' select_first([exclude_modules,[]])} \
      ~{true="--module " false="" defined(module_to_use)}~{sep=' --module ' select_first([module_to_use,[]])} \
      ~{true="--data-dir" false="" data_dir} \
      ~{true="--no-data-dir" false="" no_data_dir} \
      ~{"--data-format " + output_data_format} \
      ~{true="--zip-data-dir" false="" zip_data_dir} \
      ~{true="--export" false="" export} \
      ~{true="--flat" false="" flat} \
      ~{true="--interactive" false="" interactive} \
      ~{true="--lint" false="" lint} \
      ~{true="--pdf" false="" pdf} \
      ~{false="--no-megaqc-upload" true="" megaQC_upload} \
      ~{"--config " + config} \
      ~{"--cl-config " + config_yaml }
      MULTIQC_EXIT_CODE=$?
      set -e

      # Ensure output directory exists (MultiQC may remove it if no results found or if it crashed)
      mkdir -p "~{out_dir}"

      if [ -z "~{file_name}" ]; then
        mv "~{out_dir}/~{report_filename}_report.html" "~{out_dir}/~{report_filename}.html" 2>/dev/null || true
      fi

      # Create placeholder HTML report if MultiQC didn't create one (happens when no valid results found or on crash)
      if [ ! -f "~{out_dir}/~{report_filename}.html" ]; then
        echo "<!DOCTYPE html><html><head><meta charset=\"UTF-8\"><title>MultiQC Report</title></head><body><h1>MultiQC Report</h1><p>No analysis results found in input files.</p></body></html>" > "~{out_dir}/~{report_filename}.html"
      fi

      # Ensure data directory exists before tarring (MultiQC only creates it when results are found)
      mkdir -p "~{out_dir}/~{report_filename}_data"
      tar -c "~{out_dir}/~{report_filename}_data" | gzip -c > "~{report_filename}_data.tar.gz"
  >>>

  output {
      File multiqc_report           = "~{out_dir}/~{report_filename}.html"
      File multiqc_data_dir_tarball = "~{report_filename}_data.tar.gz"
  }

  runtime {
    memory: "8 GB"
    cpu: 16
    docker: docker
    noAddress: no_address
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem2_ssd1_v2_x2"
  }
}

task multiqc_from_bams {
  meta {
    description: "Run FastQC on a set of BAM files in parallel, then aggregate results with MultiQC. This task consolidates what was previously done by separate FastQC calls in individual tasks."
  }

  input {
    Array[File]+   input_bams

    String?        title
    String?        comment
    String         out_basename      = "multiqc"
    Boolean        full_names        = false
    Boolean        interactive       = true
    File?          config
    String?        config_yaml

    String         docker = "ghcr.io/broadinstitute/read-qc-tools:1.1.3"

    Int?           cpu              # Override auto-scaled CPU (default: 2*num_bams, capped 4-32)
    Int?           machine_mem_gb   # Override auto-scaled memory (default: 2*cpu GB)
    Int?           disk_size_gb     # Override auto-scaled disk (default: 3*input_size + 50, rounded to 375 GB)
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  parameter_meta {
    input_bams: {
      description: "Array of BAM files to run FastQC on. FastQC is run in parallel, then MultiQC aggregates all results.",
      patterns: ["*.bam"],
      category: "required"
    }
    out_basename: {
      description: "Base name for the MultiQC output file (without .html extension). Default: 'multiqc'",
      category: "optional"
    }
  }

  # Resource scaling based on number of BAMs (can be overridden by inputs)
  Int num_bams = length(input_bams)
  Int cpu_raw = num_bams * 2
  Int cpu_computed = if cpu_raw > 32 then 32 else (if cpu_raw < 4 then 4 else cpu_raw)
  Int cpu_final = select_first([cpu, cpu_computed])
  Int mem_computed = cpu_final * 2
  Int mem_final = select_first([machine_mem_gb, mem_computed])
  Int disk_computed = ceil((3 * size(input_bams, "GB") + 50) / 375.0) * 375
  Int disk_size = select_first([disk_size_gb, disk_computed])

  # Strip .html extension if present in out_basename
  String report_filename = basename(out_basename, ".html")

  command <<<
    set -ex -o pipefail

    echo "=== multiqc_from_bams START ==="
    date -u +"%Y-%m-%dT%H:%M:%SZ"
    uptime

    # Write BAM paths to file for parallel processing
    # (paths pass through a file, never spliced into this script, so they can't be parsed as code;
    # BAM names often carry sample names; drop the blank line Cromwell may write)
    BAM_LIST="bam_files.txt"
    grep -v '^[[:space:]]*$' "~{write_lines(input_bams)}" > "$BAM_LIST"

    num_bams=$(wc -l < "$BAM_LIST")
    num_cpus=$(nproc)

    # Limit concurrent jobs to CPU count (each FastQC is a Java process with its own heap)
    # Cap at num_bams if we have more CPUs than files
    num_fastqc_jobs=$num_cpus
    if [[ $num_fastqc_jobs -gt $num_bams ]]; then
      num_fastqc_jobs=$num_bams
    fi

    # Over-allocate threads: 2x the "fair share" threads per job, minimum 4
    # Initially each job gets ~(cpus/samples) actual CPU time
    # As jobs finish, remaining jobs opportunistically get more CPU time
    fair_share_threads=$(( num_cpus / num_bams ))
    if [[ $fair_share_threads -lt 1 ]]; then
      fair_share_threads=1
    fi
    num_fastqc_threads=$(( fair_share_threads * 2 ))
    if [[ $num_fastqc_threads -lt 4 ]]; then
      num_fastqc_threads=4
    fi
    export FASTQC_THREADS=$num_fastqc_threads

    echo "=== Running FastQC on $num_bams BAM files with $num_fastqc_jobs parallel jobs ($num_fastqc_threads threads each, nproc=$num_cpus) ==="
    date -u +"%Y-%m-%dT%H:%M:%SZ"

    # Create output directory for FastQC results
    mkdir -p fastqc_output

    # Define a wrapper function that handles empty BAM files gracefully
    # FastQC fails on empty BAMs, so we create placeholder outputs for those
    run_fastqc_safe() {
      local bam_file="$1"
      local out_dir="$2"
      local bam_basename=$(basename "$bam_file" .bam)
      local html_out="${out_dir}/${bam_basename}_fastqc.html"
      local zip_out="${out_dir}/${bam_basename}_fastqc.zip"

      # Check if BAM has any reads
      read_count=$(samtools view -c "$bam_file" 2>/dev/null || echo "0")

      if [[ "$read_count" -eq 0 ]]; then
        # Empty BAM: create placeholder outputs
        echo "<html><body>Input BAM has zero reads.</body></html>" > "$html_out"
        # Create a minimal valid zip file with a placeholder
        echo "Input BAM has zero reads." > "${out_dir}/${bam_basename}_fastqc_data.txt"
        (cd "$out_dir" && zip -q "${bam_basename}_fastqc.zip" "${bam_basename}_fastqc_data.txt")
        rm "${out_dir}/${bam_basename}_fastqc_data.txt"
        echo "Created placeholder FastQC output for empty BAM: $bam_file"
      else
        # Non-empty BAM: run FastQC with threading
        fastqc "$bam_file" --outdir "$out_dir" --quiet --threads $FASTQC_THREADS
      fi
    }
    export -f run_fastqc_safe

    # Run FastQC in parallel on all BAM files using the safe wrapper
    cat "$BAM_LIST" | parallel --jobs $num_fastqc_jobs \
      "run_fastqc_safe {} fastqc_output"

    echo "=== FastQC complete ==="
    date -u +"%Y-%m-%dT%H:%M:%SZ"
    uptime
    ls -la fastqc_output/

    echo "=== Running MultiQC ==="
    date -u +"%Y-%m-%dT%H:%M:%SZ"

    # title and comment pass through files, never spliced into this script, so they can't be parsed as code
    MULTIQC_TEXT_ARGS=()
    TITLE_FILE="~{write_lines(select_all([title]))}"
    if ~{defined(title)}; then
      MULTIQC_TEXT_ARGS+=(--title "$(< "$TITLE_FILE")")
    fi
    COMMENT_FILE="~{write_lines(select_all([comment]))}"
    if ~{defined(comment)}; then
      MULTIQC_TEXT_ARGS+=(--comment "$(< "$COMMENT_FILE")")
    fi

    # Run MultiQC on all FastQC outputs (it reads _fastqc.zip files)
    mkdir -p multiqc_output
    set +e
    multiqc \
      fastqc_output \
      --outdir multiqc_output \
      --filename "~{report_filename}" \
      ~{true="--fullnames" false="" full_names} \
      "${MULTIQC_TEXT_ARGS[@]}" \
      ~{true="--interactive" false="" interactive} \
      ~{"--config " + config} \
      ~{"--cl-config " + config_yaml}
    MULTIQC_EXIT_CODE=$?
    set -e
    echo "MultiQC exit code: $MULTIQC_EXIT_CODE"

    echo "=== MultiQC complete ==="
    date -u +"%Y-%m-%dT%H:%M:%SZ"
    ls -la multiqc_output/

    # Create placeholder HTML report if MultiQC didn't create one
    if [ ! -f "multiqc_output/~{report_filename}.html" ]; then
      echo "<!DOCTYPE html><html><head><meta charset=\"UTF-8\"><title>MultiQC Report</title></head><body><h1>MultiQC Report</h1><p>No analysis results found in input files.</p></body></html>" > "multiqc_output/~{report_filename}.html"
    fi

    # Create data tarball
    mkdir -p "multiqc_output/~{report_filename}_data"
    tar -c "multiqc_output/~{report_filename}_data" | gzip -c > "~{report_filename}_data.tar.gz"

    # Move FastQC HTML files to working directory for output
    mv fastqc_output/*_fastqc.html . 2>/dev/null || true

    echo "=== multiqc_from_bams END ==="
    date -u +"%Y-%m-%dT%H:%M:%SZ"
    uptime

    cat /proc/uptime | cut -f 1 -d ' ' > UPTIME_SEC
    cat /proc/loadavg | cut -f 3 -d ' ' > LOAD_15M
    set +o pipefail
    { if [ -f /sys/fs/cgroup/memory.peak ]; then cat /sys/fs/cgroup/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.peak ]; then cat /sys/fs/cgroup/memory/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.max_usage_in_bytes ]; then cat /sys/fs/cgroup/memory/memory.max_usage_in_bytes; else echo "0"; fi; } > MEM_BYTES
  >>>

  output {
    File        multiqc_report            = "multiqc_output/~{report_filename}.html"
    File        multiqc_data_dir_tarball  = "~{report_filename}_data.tar.gz"
    Array[File] fastqc_html               = glob("*_fastqc.html")
    Int         max_ram_gb                = ceil(read_float("MEM_BYTES")/1000000000)
    Int         runtime_sec               = ceil(read_float("UPTIME_SEC"))
    Int         cpu_load_15min            = ceil(read_float("LOAD_15M"))
  }

  runtime {
    docker: docker
    noAddress: no_address
    memory: "~{mem_final} GB"
    cpu:    cpu_final
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd1_v2_x8"
  }
}

task compare_two_genomes {
  input {
    File   genome_one
    File   genome_two
    String out_basename

    String docker = "broadinstitute/viral-ngs:3.0.31-assemble"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  Int disk_size = 50

  command <<<
    set -ex -o pipefail
    assembly --version | tee VERSION
    assembly alignment_summary "~{genome_one}" "~{genome_two}" --outfileName "~{out_basename}.txt" --printCounts --loglevel=DEBUG
    cat /proc/uptime | cut -f 1 -d ' ' > UPTIME_SEC
    cat /proc/loadavg > CPU_LOAD
    set +o pipefail
    { if [ -f /sys/fs/cgroup/memory.peak ]; then cat /sys/fs/cgroup/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.peak ]; then cat /sys/fs/cgroup/memory/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.max_usage_in_bytes ]; then cat /sys/fs/cgroup/memory/memory.max_usage_in_bytes; else echo "0"; fi } > MEM_BYTES
  >>>

  output {
    File   comparison_table = "~{out_basename}.txt"
    Int    max_ram_gb       = ceil(read_float("MEM_BYTES")/1000000000)
    Int    runtime_sec      = ceil(read_float("UPTIME_SEC"))
    String cpu_load         = read_string("CPU_LOAD")
    String viralngs_version = read_string("VERSION")
  }

  runtime {
    memory: "3 GB"
    cpu: 2
    docker: docker
    noAddress: no_address
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd1_v2_x2"
    preemptible: 1
  }
}


