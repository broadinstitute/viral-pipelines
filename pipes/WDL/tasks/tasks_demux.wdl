version 1.1

task merge_tarballs {
  input {
    Array[File]+ tar_chunks
    String       out_filename

    Int?         machine_mem_gb
    String       docker = "broadinstitute/viral-ngs:3.0.31-core"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  Int disk_size = 2625

  command <<<
    set -ex -o pipefail

    if [ -z "$TMPDIR" ]; then
      export TMPDIR=$(pwd)
    fi

    file_utils --version | tee VERSION

    file_utils merge_tarballs \
      ~{out_filename} ~{sep=' ' tar_chunks} \
      --loglevel=DEBUG
  >>>

  output {
    File   combined_tar     = "~{out_filename}"
    String viralngs_version = read_string("VERSION")
  }

  runtime {
    docker: docker
    noAddress: no_address
    memory: "~{select_first([machine_mem_gb, 7])} GB"
    cpu: 16
    disks: "local-disk ~{disk_size} LOCAL"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd2_v2_x16"
    preemptible: 0
  }
}

task samplesheet_rename_ids {
  input {
    File   old_sheet
    File?  rename_map
    String old_id_col = 'internal_id'
    String new_id_col = 'external_id'
  }
  parameter_meta { 
    old_sheet: {
      description: "Illumina file with old sample names.",
      category: "required"
    }
    rename_map: {
      description: "New sample name sheet.",
      category: "required"
    }
  }
  String new_base = basename(old_sheet, '.txt')
  Int disk_size = 50
  command <<<
    python3 << CODE
    import csv
    # read in the rename_map file
    old_to_new = {}
    with open('~{default="/dev/null" rename_map}', 'rt') as inf:
      for row in csv.DictReader(inf, delimiter='\t'):
        old_to_new[row['~{old_id_col}']] = row['~{new_id_col}']

    # change all ids in the sample column to new ids
    with open('~{old_sheet}', 'rt') as inf:
      reader = csv.DictReader(inf, delimiter='\t')
      with open('~{new_base}.renamed.txt', 'w', newline='') as outf:
        writer = csv.DictWriter(outf, reader.fieldnames, delimiter='\t', dialect=csv.unix_dialect, quoting=csv.QUOTE_MINIMAL)
        writer.writeheader()
        for row in reader:
          row['sample'] = old_to_new.get(row['sample'], row['sample'])
          writer.writerow(row)
    CODE
  >>>
  output {
    File new_sheet = '~{new_base}.renamed.txt'
  }
  runtime {
    docker: "python:slim"
    noAddress: true
    memory: "1 GB"
    cpu: 1
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd1_v2_x2"
  }
}

task revcomp_i5 {
  input {
    File    old_sheet
    Boolean revcomp=true
    String  docker = "quay.io/broadinstitute/py3-bio:0.1.22"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker
  String new_base = basename(basename(old_sheet, '.txt'), '.tsv')
  Int disk_size = 50
  command <<<
    python3 << CODE
    import csv
    import Bio.Seq
    old_sheet = "~{old_sheet}"
    revcomp = ~{true="True" false="False" revcomp}

    with open(old_sheet, "rt") as inf:
      with open('~{new_base}'+'.revcompi5.tsv', 'wt') as outf:
        if revcomp:
          sheet = csv.DictReader(inf, delimiter='\t')
          writer = csv.DictWriter(outf, sheet.fieldnames, delimiter='\t', dialect=csv.unix_dialect, quoting=csv.QUOTE_MINIMAL)
          writer.writeheader()
          for row in sheet:
            if row.get('barcode_2') \
              and all(s in 'ATGC' for s in row['barcode_2']):
              row['barcode_2'] = str(Bio.Seq.Seq(row['barcode_2']).reverse_complement())
            writer.writerow(row)
        else:
          # nop
          outf.write(inf.read())
    CODE
  >>>
  output {
    File new_sheet = '~{new_base}.revcompi5.tsv'
  }
  runtime {
    docker: docker
    noAddress: no_address
    memory: "1 GB"
    cpu:    1
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB"
    dx_instance_type: "mem1_ssd1_v2_x2"
  }
}

task illumina_demux {
  input {
    File   flowcell_tgz
    Int     lane=1
    
    File?   samplesheet
    File?   runinfo
    String? sequencingCenter

    Boolean        rev_comp_barcodes_before_demux = false
    Array[String]? barcode_columns_to_rev_comp

    Boolean sort_reads=true

    Boolean emit_unmatched_reads_bam=false
    
    String? flowcell
    Int?    minimumBaseQuality = 10
    Int?    maxMismatches = 0
    Int?    minMismatchDelta
    Int?    maxNoCalls
    String? readStructure
    Int?    minimumQuality
    Int?    threads
    String? runStartDate
    Int?    maxRecordsInRam
    Int?    numberOfNegativeControls

    # --- options specific to inner barcode demux ---
    Int     inner_barcode_trim_r1_right_of_barcode = 10
    Int     inner_barcode_predemux_trim_r1_3prime  = 18
    Int     inner_barcode_predemux_trim_r2_5prime  = 18
    Int     inner_barcode_predemux_trim_r2_3prime  = 18

    # --- options for debugging or special use ------
    Int?    tileLimit  
    Int?    firstTile

    # --- options for VM shape ----------------------
    Int?    machine_mem_gb
    # Note: GCP local SSDs must be allocated in pairs (2, 4, 8, 16, 24 × 375GB), so use 3000 (8 SSDs) instead of 2625 (7 SSDs)
    Int     disk_size = 3000
    String  docker    = "broadinstitute/viral-ngs:3.0.31-core"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  parameter_meta {
      flowcell_tgz: {
          description: "Illumina BCL directory compressed as tarball. Must contain RunInfo.xml (unless overridden by runinfo), SampleSheet.csv (unless overridden by samplesheet), RTAComplete.txt, and Data/Intensities/BaseCalls/*",
          patterns: ["*.tar.gz", ".tar.zst", ".tar.bz2", ".tar.lz4", ".tgz"]
      }
      samplesheet: {
        description: "TSV or CSV file with sample names, library IDs, and the barcode or barcodes (indices) associated with each sample, in addition to other per-sample attributes.",
        category: "required"
      }
      runinfo: { 
        description: "if we are overriding the RunInfo file, use the path of the file provided. Otherwise the default will be RunInfo.xml. ",
        category: "advanced"
      }
      rev_comp_barcodes_before_demux: {
        description: "Reverse-complement the barcode(s) before demultiplexing. By default, this action applies to values in the 'barcode_2' column unless overridden by 'barcode_columns_to_rev_comp'.",
        category: "advanced"
      }
      barcode_columns_to_rev_comp: {
        description: "Columns in the sample sheet to reverse-complement. Only used if 'rev_comp_barcodes_before_demux' is true. Defaults to 'barcode_2'.",
        category: "advanced"
      }
  }

  # WDL 1.0 files running under miniwdl 1.12 cannot contain nested curly braces outside the command block
  String tarball_base                   = basename(basename(basename(basename(flowcell_tgz, '.zst'), '.gz'), '.tar'), '.tgz')
  String out_base                       = tarball_base + '-L~{lane}'
  String splitcode_outdir               = "inner_barcode_demux"
  String default_revcomp_barcode_column = "barcode_2"

  command <<<
    set -ex -o pipefail

    # find N% memory
    mem_in_mb=$(/opt/viral-ngs/scripts/calc_mem.py mb 85)

    if [ -z "$TMPDIR" ]; then
      export TMPDIR="$(pwd)/tmp"
    fi

    mkdir -p "$TMPDIR"
    echo "TMPDIR: $TMPDIR"
    FLOWCELL_DIR=$(mktemp -d)
    read_utils --version | tee VERSION

    read_utils extract_tarball \
      "~{flowcell_tgz}" $FLOWCELL_DIR \
      --loglevel=DEBUG

    # if we are overriding the RunInfo file, use the path of the file provided. Otherwise find the file
    if [ -n "~{runinfo}" ]; then
      RUNINFO_FILE="~{runinfo}"
    else
      # full RunInfo.xml path
      RUNINFO_FILE="$(find $FLOWCELL_DIR -type f -name 'RunInfo.xml' | head -n 1)"
    fi
    
    # Parse the lane count & run ID from RunInfo.xml file
    lane_count=$(xmllint --xpath "string(//Run/FlowcellLayout/@LaneCount)" "$RUNINFO_FILE")
    if [ -z "$lane_count" ]; then
        echo "Could not parse LaneCount from RunInfo.xml. Please check RunInfo.xml is properly formatted"
    fi

    surface_count=$(xmllint --xpath "string(//Run/FlowcellLayout/@SurfaceCount)" "$RUNINFO_FILE")
    if [ -z "$surface_count" ]; then
        echo "Could not parse SurfaceCount from RunInfo.xml. Please check RunInfo.xml is properly formatted"
    fi

    swath_count=$(xmllint --xpath "string(//Run/FlowcellLayout/@SwathCount)" "$RUNINFO_FILE")
    if [ -z "$swath_count" ]; then
        echo "Could not parse SwathCount from RunInfo.xml. Please check RunInfo.xml is properly formatted"
    fi

    tile_count=$(xmllint --xpath "string(//Run/FlowcellLayout/@TileCount)" "$RUNINFO_FILE")
    if [ -z "$tile_count" ]; then
        echo "Could not parse TileCount from RunInfo.xml. Please check RunInfo.xml is properly formatted"
    fi

    # total data size more roughly tracks total tile count
    total_tile_count=$(( ${lane_count:-1} * ${surface_count:-1} * \
                         ${swath_count:-1} * ${tile_count:-1} ))

    demux_threads="$(nproc --all)"
    if [ "$total_tile_count" -le 2 ]; then
        echo "Detected $total_tile_count tiles, interpreting as MiSeq nano run."
    elif [ "$total_tile_count" -le 8 ]; then
        echo "Detected $total_tile_count tiles, interpreting as MiSeq micro run."
    elif [ "$total_tile_count" -le 16 ]; then
        echo "Detected $total_tile_count tiles, interpreting as iSeq run."
    elif [ "$total_tile_count" -le 28 ]; then
        echo "Detected $total_tile_count tiles, interpreting as MiSeq run."
    elif [ "$total_tile_count" -le 38 ]; then
        echo "Detected $total_tile_count tiles, interpreting as MiSeq run."
    elif [ "$total_tile_count" -le 128 ]; then
        echo "Detected $total_tile_count tiles, interpreting as HiSeq2k run."
    elif [ "$total_tile_count" -le 132 ]; then
        echo "Detected $total_tile_count tiles, interpreting as NextSeq 2000 P2 run."
    elif [ "$total_tile_count" -le 264 ]; then
        echo "Detected $total_tile_count tiles, interpreting as NextSeq 2000 P3 run."
    elif [ "$total_tile_count" -le 288 ]; then
        # increase the number of reads in ram per-tile for NextSeq, since the tiles are larger
        # without this setting, reads will spill to disk and may read the limit
        # on the number of files that can be opened
        # max_reads_in_ram_per_tile=1500000 # deprecared in newer versions of picard, to be removed
        demux_threads=32 # with NovaSeq-size output, OOM errors can sporadically occur with higher thread counts
        max_records_in_ram=1000000
        echo "Detected $total_tile_count tiles, interpreting as NextSeq (mid-output) run."
    elif [ "$total_tile_count" -le 624 ]; then
        demux_threads=32 # with NovaSeq-size output, OOM errors can sporadically occur with higher thread counts
        mem_in_mb=$(/opt/viral-ngs/scripts/calc_mem.py mb 80)
        # max_reads_in_ram_per_tile=600000 # deprecared in newer versions of picard, to be removed
        max_records_in_ram=2000000
        echo "Detected $total_tile_count tiles, interpreting as NovaSeq SP run."
    elif [ "$total_tile_count" -le 768 ]; then
        echo "Detected $total_tile_count tiles, interpreting as HiSeq4k run."
    elif [ "$total_tile_count" -le 864 ]; then
        # increase the number of reads in ram per-tile for NextSeq, since the tiles are larger
        # without this setting, reads will spill to disk and may read the limit
        # on the number of files that can be opened
        # max_reads_in_ram_per_tile=1500000 # deprecared in newer versions of picard, to be removed
        max_records_in_ram=2500000
        echo "Detected $total_tile_count tiles, interpreting as NextSeq (high-output) run."
    elif [ "$total_tile_count" -le 896 ]; then
        echo "Detected $total_tile_count tiles, interpreting as HiSeq4k run."
    elif [ "$total_tile_count" -le 1408 ]; then
        demux_threads=32 # with NovaSeq-size output, OOM errors can sporadically occur with higher thread counts
        mem_in_mb=$(/opt/viral-ngs/scripts/calc_mem.py mb 80)
        # max_reads_in_ram_per_tile=600000 # deprecared in newer versions of picard, to be removed
        max_records_in_ram=10000000
        echo "Detected $total_tile_count tiles, interpreting as NovaSeq S2 run."
        echo "  **Note: Q20 threshold used since NovaSeq with RTA3 writes only four Q-score values: 2, 12, 23, and 37.**"
        echo "    See: https://www.illumina.com/content/dam/illumina-marketing/documents/products/appnotes/novaseq-hiseq-q30-app-note-770-2017-010.pdf"
    elif [ "$total_tile_count" -le 3744 ]; then
        demux_threads=32 # with NovaSeq-size output, OOM errors can sporadically occur with higher thread counts
        mem_in_mb=$(/opt/viral-ngs/scripts/calc_mem.py mb 80)
        max_records_in_ram=2000000
        echo "Detected $total_tile_count tiles, interpreting as NovaSeq run."
        echo "  **Note: Q20 threshold used since NovaSeq with RTA3 writes only four Q-score values: 2, 12, 23, and 37.**"
        echo "    See: https://www.illumina.com/content/dam/illumina-marketing/documents/products/appnotes/novaseq-hiseq-q30-app-note-770-2017-010.pdf"
    elif [ "$total_tile_count" -gt 3744 ]; then
        demux_threads=30 # with NovaSeq-size output, OOM errors can sporadically occur with higher thread counts
        mem_in_mb=$(/opt/viral-ngs/scripts/calc_mem.py mb 80)
        # max_reads_in_ram_per_tile=600000 # deprecared in newer versions of picard, to be removed
        max_records_in_ram=2000000
        echo "Tile count: $total_tile_count tiles (unknown instrument type)."
    fi

    # use the passed-in (or default) WDL value first, then fall back to the auto-scaled value
    # if the result of this is null (nothing is passed in, no autoscaled value, no param is passed to the command)
    if [ -n "~{minimumBaseQuality}" ]; then demux_min_base_quality="~{minimumBaseQuality}"; else demux_min_base_quality="$demux_min_base_quality"; fi
    if [ -n "$demux_min_base_quality" ]; then demux_min_base_quality="--minimum_base_quality=$demux_min_base_quality";fi
    
    if [ -n "~{threads}" ]; then demux_threads="~{threads}"; else demux_threads="$demux_threads"; fi
    if [ -n "$demux_threads" ]; then demux_threads="--threads=$demux_threads"; fi
    
    if [ -n "~{maxRecordsInRam}" ]; then max_records_in_ram="~{maxRecordsInRam}"; else max_records_in_ram="$max_records_in_ram"; fi
    if [ -n "$max_records_in_ram" ]; then max_records_in_ram="--max_records_in_ram=$max_records_in_ram"; fi

    # Inspect ~{samplesheet} tsv file for the presence of duplicated (barcode_1,barcode_2) pairs, and/or 
    # the presence of a barcode_3 column with values in at least some of the rows.
    # We can lean on a Python call out to the SampleSheet class in illumina for this.
    collapse_duplicated_barcodes="false"
    sample_sheet_barcode_collapse_potential=$(python -c 'import os; import viral_ngs.illumina as il; ss=il.SampleSheet(os.path.realpath("~{samplesheet}"),allow_non_unique=True, collapse_duplicates=False); ssc=il.SampleSheet(os.path.realpath("~{samplesheet}"),allow_non_unique=True, collapse_duplicates=True); print("sheet_collapse_possible_true") if len(ss.get_rows())!=len(ssc.get_rows()) else print("sheet_collapse_possible_false")')
    if [[ "$sample_sheet_barcode_collapse_potential" == "sheet_collapse_possible_true" ]]; then
      collapse_duplicated_barcodes="true"
      collapsed_barcodes_output_samplesheet_arg="--collapse_duplicated_barcodes=barcodes_if_collapsed.tsv"
      echo "Detected potential for barcode pair collapsing in provided sample sheet. Treating as two-stage demultiplexing..."
    else
      collapse_duplicated_barcodes="false"
      collapsed_barcodes_output_samplesheet_arg=""
      echo "No potential for barcode pair collapsing detected in provided sample sheet. Proceeding with single-stage demultiplexing."
    fi

    # dump sample names from input sample sheet 'sample' col to sample_names.txt
    sample_names_expected_from_samplesheet_list_txt="sample_names.txt"
    python -c 'import os; import viral_ngs.illumina as il; ss=il.SampleSheet(os.path.realpath("~{samplesheet}"),allow_non_unique=True, collapse_duplicates=False); sample_name_list=[r["sample"]+"\n" for r in ss.get_rows()]; f=open("'${sample_names_expected_from_samplesheet_list_txt}'", "w"); f.writelines(sample_name_list); f.close()'
    
    cols_to_revcomp="~{sep=' ' select_first([barcode_columns_to_rev_comp,[default_revcomp_barcode_column]])}"

    # run metadata strings pass through files, never spliced into this script, so they can't be parsed as code
    DEMUX_META_ARGS=()
    # optional_arg FLAG DEFINED FILE: pass FLAG=<contents of FILE> if DEFINED is true (from WDL
    # defined(); a file test cannot tell, since Cromwell writes write_lines([]) as a lone newline)
    optional_arg () {
      if [ "$2" = true ]; then
        DEMUX_META_ARGS+=("$1=$(< "$3")")
      fi
    }
    optional_arg --sequencing_center ~{defined(sequencingCenter)} "~{write_lines(select_all([sequencingCenter]))}"
    optional_arg --flowcell          ~{defined(flowcell)} "~{write_lines(select_all([flowcell]))}"
    optional_arg --read_structure    ~{defined(readStructure)} "~{write_lines(select_all([readStructure]))}"
    optional_arg --run_start_date    ~{defined(runStartDate)} "~{write_lines(select_all([runStartDate]))}"

    # note that we are intentionally setting --threads to about 2x the core
    # count. seems to still provide speed benefit (over 1x) when doing so.
    illumina illumina_demux \
      $FLOWCELL_DIR \
      ~{lane} \
      . \
      ~{'--sampleSheet="' + samplesheet + '"'} \
      ~{'--runInfo="' + runinfo + '"'} \
      "${DEMUX_META_ARGS[@]}" \
      --outMetrics=metrics.txt \
      --commonBarcodes=barcodes.txt \
      $demux_min_base_quality \
      ~{'--max_mismatches=' + maxMismatches} \
      ~{'--min_mismatch_delta=' + minMismatchDelta} \
      ~{'--max_no_calls=' + maxNoCalls} \
      ~{'--minimum_quality=' + minimumQuality} \
      ~{'--tile_limit=' + tileLimit} \
      ~{'--first_tile=' + firstTile} \
      ~{true="--sort=true" false="--sort=false" sort_reads} \
      ~{true='--rev_comp_barcodes_before_demux ' false='' rev_comp_barcodes_before_demux} ~{true="$cols_to_revcomp" false='' rev_comp_barcodes_before_demux} \
      $max_records_in_ram \
      --JVMmemory="$mem_in_mb"m \
      $demux_threads \
      --append_run_id \
      --compression_level=5 \
      --out_meta_by_sample meta_by_sample.json \
      --out_meta_by_filename meta_by_fname.json \
      --out_runinfo runinfo.json \
      --tmp_dir "$TMPDIR" \
      $collapsed_barcodes_output_samplesheet_arg \
      --loglevel=DEBUG

    ls -lah

    { if [ -f /sys/fs/cgroup/memory.peak ]; then cat /sys/fs/cgroup/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.peak ]; then cat /sys/fs/cgroup/memory/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.max_usage_in_bytes ]; then cat /sys/fs/cgroup/memory/memory.max_usage_in_bytes; else echo "0"; fi; }

    # if barcodes.txt exists
    if [ -f "barcodes.txt" ]; then
      echo "Barcodes file found, proceeding..."
      echo "Lines in barcodes.txt: $(wc -l barcodes.txt | awk '{print $1}')"
    else
      echo "No barcodes file found. Exiting."
      exit 1
    fi
    
    illumina guess_barcodes \
      ~{'--number_of_negative_controls ' + numberOfNegativeControls} \
      --expected_assigned_fraction=0 \
      barcodes.txt \
      metrics.txt \
      barcodes_outliers.txt

    illumina flowcell_metadata --inDir $FLOWCELL_DIR flowcellMetadataFile.tsv

    mkdir -p picard_bams unmatched unmatched_picard picard_demux_metadata

    # move picard outputs to separate subdirs (for now)
    mv ./meta_by_sample.json ./meta_by_fname.json picard_demux_metadata
    mv ./*.bam picard_bams    

    # ======= inner barcode demux =======
    # if we collapsed barcode pairs, we need to run splitcode_demux
    if [ -f "barcodes_if_collapsed.tsv" ]; then
      mkdir -p ./~{splitcode_outdir}

      illumina splitcode_demux \
      ./picard_bams \
      ~{lane} \
      ~{splitcode_outdir} \
      ~{'--trim_r1_right_of_barcode ' + inner_barcode_trim_r1_right_of_barcode} \
      ~{'--predemux_trim_r1_3prime '  + inner_barcode_predemux_trim_r1_3prime} \
      ~{'--predemux_trim_r2_5prime '  + inner_barcode_predemux_trim_r2_5prime} \
      ~{'--predemux_trim_r2_3prime '  + inner_barcode_predemux_trim_r2_3prime} \
      ~{'--sampleSheet="' + samplesheet + '"'} \
      "--runInfo=${RUNINFO_FILE}" \
      --illuminaRunDirectory=$FLOWCELL_DIR \
      $demux_threads \
      --out_meta_by_sample ~{splitcode_outdir}/meta_by_sample.json \
      --out_meta_by_filename ~{splitcode_outdir}/meta_by_fname.json \
      ~{'--runInfo=' + runinfo} \
      --loglevel DEBUG
      
      # Rename splitcode splitcode metrics files
      mv ./~{splitcode_outdir}/bc2sample_lut.csv              ./~{splitcode_outdir}/inner_barcode_demux_metrics.csv
      mv ./~{splitcode_outdir}/bc2sample_lut_picard-style.txt ./~{splitcode_outdir}/inner_barcode_demux_metrics_picard-style.txt
    fi
    # ======= end inner barcode demux =======


    # --- consolidate metadata json files ---
    # ToDo: make sure single-demux IDs do not collide with splitcode IDs?
    json_dirs_to_check=("./picard_demux_metadata" "./~{splitcode_outdir}")
    for jsonfile in "meta_by_fname.json" "meta_by_sample.json"; do
        echo ""
        json_paths_to_merge=""
        echo "Checking for $jsonfile in:"
        for json_dir in "${json_dirs_to_check[@]}"; do
            json_full_path="${json_dir}/${jsonfile}"
            if [ -f "${json_full_path}" ]; then
                printf "      [found] %s\n" "$json_full_path"
                json_paths_to_merge="${json_paths_to_merge} ${json_full_path}"
            else
                printf "  [not found] %s\n" "$json_full_path"
                continue 
            fi
        done
        printf "   Merging metadata from:\n\t$json_paths_to_merge\n\n"

        # perform the merge with jq
        jq -rn \
          --rawfile sample_list "${sample_names_expected_from_samplesheet_list_txt}" '
            (reduce inputs as $jsf ({}; . += $jsf))
            | .[] |= select(
                .sample
                | IN($sample_list | split("\n")[])
              )
            | .
          ' \
          ${json_paths_to_merge} \
        | tee "./${jsonfile}"
    done
    # ---------------------------------------


    # ---- output bam basenames to file -----
    # output basenames (with extensions) for expected bam files to list in file
    OUT_BASENAMES_WITH_EXT=bam_basenames_with_ext.txt
    jq -r \
      --rawfile sample_list "$sample_names_expected_from_samplesheet_list_txt" \
      '
        .[] |= select(
          .sample
          | IN($sample_list | split("\n")[])
        )
        | .
        | keys[]
        | (.|= . + ".bam")
      ' \
      meta_by_fname.json > $OUT_BASENAMES_WITH_EXT
    # ---------------------------------------


    # --------- stage output bams -----------
    # glob the various bam files and direct them to the appropriate locations

    # set the 'nullglob' shell option
    # this is needed to prevent the shell from treating unmatched glob expansions as literal strings
    #   (i.e. so './{picard_bams,~{splitcode_outdir}}/*.bam' [note the empty/invalid last element in brace expansion] 
    #   does not output the literal '*.bam' as part of the expansion if ~{splitcode_outdir} does not exist)
    # see:
    #   https://www.gnu.org/software/bash/manual/html_node/The-Shopt-Builtin.html
    #   https://linux.die.net/man/1/bash#:~:text=splitting%20is%20performed.-,Pathname%20Expansion,-After%20word%20splitting
    #   https://linux.die.net/man/1/bash#:~:text=see%20PARAMETERS).-,Brace%20Expansion,-Brace%20expansion%20is
    # NB: this is a bash-specific option and assumes the WDL executor is using bash to run the command block of this task
    NULLGLOB_STARTING_STATE=$(shopt -p | grep nullglob)
    shopt -s nullglob

    OUT_BASENAMES=bam_basenames.txt
    bams_created=(./{picard_bams,~{splitcode_outdir}}/*.bam)
    for bam in "${bams_created[@]}"; do
      # check if the bam file exists
      if [ ! -e "${bam}" ]; then
        echo "BAM file not found after previously seeing it in picard_bams/ or ~{splitcode_outdir}: ${bam}"
        continue
      fi
      echo "Staging before task completion: $bam"
      if [[ "$(basename $bam .bam)" =~ ^[Uu]nmatched.*$ ]]; then
        #if bam basename is (case-insensitive) unmatched*.bam
        if ~{true="true" false="false" emit_unmatched_reads_bam}; then
          # if we are emitting unmatched reads as a bam, 
          # move bams containing such reads to a separate subdir for later merging
          echo "Moving unmatched ${bam} to ./unmatched/"
          mv "${bam}" ./unmatched/
        else
          # otherwise remove the unmatched bam
          echo "Removing unmatched bam: ${bam}"
          rm "${bam}"
        fi
      else
        # use grep to determine if the bam file found 
        # is one we expect from the sample sheet (i.e. not a pooled bam from collapsed barcodes)
        if grep -q "$(basename $bam .bam)" $OUT_BASENAMES_WITH_EXT; then
          echo "Moving ${bam} to ./"
          mv "$bam" . && \
            echo "$(basename $bam .bam)" >> $OUT_BASENAMES
        else
          # otherwise remove the bam
          echo "Removing ${bam}"
          rm "${bam}"
        fi
      fi
    done

    # restore initial state of the nullglob bash option
    eval "$NULLGLOB_STARTING_STATE"
    # ---------------------------------------


    # ----- merge picard-style metrics ------
    mv metrics.txt "./picard_demux_metadata/~{out_base}-demux_metrics.txt"
    (
      # 1) From file1: remove lines starting with "#" and empty lines
      #    then add "DEMUX_TYPE" header and "illumina_picard" as appropriate
      grep -v '^#' "./picard_demux_metadata/~{out_base}-demux_metrics.txt" \
        | grep -v '^[[:space:]]*$' \
        | awk 'BEGIN { OFS="\t" }
           /^BARCODE/ {
             print $0, "DEMUX_TYPE"
             next
           }
           {
             print $0, "illumina_picard"
           }'
      
      if [ -f "barcodes_if_collapsed.tsv" ]; then
        # 2) From file2: remove lines starting with "#", remove the header line if it begins with "BARCODE", and remove empty lines
        #    then append "inline_splitcode" to each data row.
        grep -v '^#' "~{splitcode_outdir}/inner_barcode_demux_metrics_picard-style.txt" \
          | grep -v '^BARCODE' \
          | grep -v '^[[:space:]]*$' \
          | awk 'BEGIN { OFS="\t" }
             {
               print $0, "inline_splitcode"
             }'
      fi
    ) > "~{out_base}-demux_metrics.txt"
    # ---------------------------------------


    # ---- merge unmapped bams (optional) ---
    # if unmatched bam files should be part of the output
    if ~{true="true" false="false" emit_unmatched_reads_bam}; then
      if [ -f "barcodes_if_collapsed.tsv" ]; then
        # if we collapsed duplicated barcodes, we need to merge the unmatched bams
        read_utils merge_bams unmatched/*.bam ./unmatched.bam
      else
        # otherwise we only have the single bam of unmatched reads from picard
        mv unmatched/Unmatched.picard.bam ./unmatched.bam
      fi
    fi
    # ---------------------------------------

    mv runinfo.json "~{out_base}-runinfo.json"

    cat /proc/uptime | cut -f 1 -d ' ' > UPTIME_SEC
    cat /proc/loadavg | cut -f 3 -d ' ' > LOAD_15M
    set +o pipefail
    { if [ -f /sys/fs/cgroup/memory.peak ]; then cat /sys/fs/cgroup/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.peak ]; then cat /sys/fs/cgroup/memory/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.max_usage_in_bytes ]; then cat /sys/fs/cgroup/memory/memory.max_usage_in_bytes; else echo "0"; fi; } > MEM_BYTES
  >>>

  output {
    File        metrics                  = "~{out_base}-demux_metrics.txt"
    File        metrics_picard           = "./picard_demux_metadata/~{out_base}-demux_metrics.txt"
    File        commonBarcodes           = "barcodes.txt"
    File        outlierBarcodes          = "barcodes_outliers.txt"
    Array[File] raw_reads_unaligned_bams = glob("*.bam")
    File?       unmatched_reads_bam      = "unmatched.bam"
    Int         max_ram_gb               = ceil(read_float("MEM_BYTES")/1000000000)
    Int         runtime_sec              = ceil(read_float("UPTIME_SEC"))
    Int         cpu_load_15min           = ceil(read_float("LOAD_15M"))

    File? metrics_inner_barcode_demux_csv                     = "./~{splitcode_outdir}/inner_barcode_demux_metrics.csv"
    File? metrics_inner_barcode_demux_picard_style            = "./~{splitcode_outdir}/inner_barcode_demux_metrics_picard-style.txt"
    File? reads_per_pool_inner_barcode_demux_pdf              = "./~{splitcode_outdir}/reads_per_pool.pdf"
    File? reads_per_pool_inner_barcode_demux_png              = "./~{splitcode_outdir}/reads_per_pool.png"
    File? reads_per_pool_sorted_curve_inner_barcode_demux_pdf = "./~{splitcode_outdir}/reads_per_pool_sorted_curve.pdf"
    File? reads_per_pool_sorted_curve_inner_barcode_demux_png = "./~{splitcode_outdir}/reads_per_pool_sorted_curve.png"

    String      instrument_model         = read_json("~{out_base}-runinfo.json")["sequencer_model"]
    String      flowcell_lane_count      = read_json("~{out_base}-runinfo.json")["lane_count"]

    String      viralngs_version         = read_string("VERSION")

    Map[String,Map[String,String]] meta_by_sample        = read_json('meta_by_sample.json')
    Map[String,Map[String,String]] meta_by_filename      = read_json('meta_by_fname.json')
    Map[String,String]             run_info              = read_json("~{out_base}-runinfo.json")
    File                           meta_by_sample_json   = 'meta_by_sample.json'
    File                           meta_by_filename_json = 'meta_by_fname.json'
    File                           run_info_json         = "~{out_base}-runinfo.json"
  }

  runtime {
    docker: docker
    noAddress: no_address
    memory: "~{select_first([machine_mem_gb, 200])} GB"
    cpu: 32
    disks: "local-disk ~{disk_size} LOCAL"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem3_ssd2_v2_x32"
    dx_timeout: "20H"
    preemptible: 0  # this is the very first operation before scatter, so let's get it done quickly & reliably
  }
}

task map_map_setdefault {
  input {
    File          map_map_json
    Array[String] sub_keys
  }
  Int disk_size = 20
  command <<<
    python3 << CODE
    import json
    sub_keys = '~{sep="*" sub_keys}'.split('*')
    with open('~{map_map_json}', 'rt') as inf:
      out = json.load(inf)
    for k in out.keys():
      for sub_key in sub_keys:
        out[k].setdefault(sub_key, "")
    with open('out.json', 'wt') as outf:
      json.dump(out, outf, indent=2)
    CODE
  >>>
  output {
    File out_json = 'out.json'
  }
  runtime {
    docker: "python:slim"
    noAddress: true
    memory: "1 GB"
    cpu: 1
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB"
    dx_instance_type: "mem1_ssd1_v2_x2"
  }
}

task merge_maps {
  input {
    Array[File] maps_jsons
  }
  Int disk_size = 20
  command <<<
    python3 << CODE
    import json
    infiles = '~{sep='*' maps_jsons}'.split('*')
    out = {}
    for fname in infiles:
      with open(fname, 'rt') as inf:
        out.update(json.load(inf))
    with open('out.json', 'wt') as outf:
      json.dump(out, outf, indent=2)
    CODE
  >>>
  output {
    Map[String,Map[String,String]] merged      = read_json('out.json')
    File                           merged_json = 'out.json'
  }
  runtime {
    docker: "python:slim"
    noAddress: true
    memory: "1 GB"
    cpu: 1
    disks: "local-disk ~{disk_size} LOCAL"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd1_v2_x2"
  }
}

task group_fastq_pairs {
  meta {
    description: "Groups FASTQ files into R1/R2 pairs based on DRAGEN naming convention. Supports paired-end and single-end FASTQs. Uses string operations only to avoid file localization."
  }

  input {
    Array[String] fastq_uris
  }

  parameter_meta {
    fastq_uris: {
      description: "Array of FASTQ file URIs (as strings, not File type) to be paired. Files should follow DRAGEN naming convention with _R1_ or _R2_ in the filename.",
      category: "required"
    }
  }

  Int disk_size = 50

  command <<<
    python3 << CODE
    import re
    from collections import defaultdict

    # Parse FASTQ URIs from write_lines (one per line)
    with open('~{write_lines(fastq_uris)}', 'r') as f:
        fastq_uris = [line.strip() for line in f if line.strip()]

    # Group by base name (everything except R1/R2 and extension)
    # DRAGEN pattern: *_R1_*.fastq.gz or *_R2_*.fastq.gz
    groups = defaultdict(lambda: {'R1': None, 'R2': None})

    r1_pattern = re.compile(r'(.+)_R1_(.+\.fastq(?:\.gz)?)$')
    r2_pattern = re.compile(r'(.+)_R2_(.+\.fastq(?:\.gz)?)$')

    for uri in fastq_uris:
        # Get basename from URI (handles both local paths and gs://, s3://, etc.)
        basename = uri.split('/')[-1]

        # Try to match R1 pattern
        r1_match = r1_pattern.search(basename)
        if r1_match:
            base_key = r1_match.group(1) + '_' + r1_match.group(2)
            groups[base_key]['R1'] = uri
            continue

        # Try to match R2 pattern
        r2_match = r2_pattern.search(basename)
        if r2_match:
            base_key = r2_match.group(1) + '_' + r2_match.group(2)
            groups[base_key]['R2'] = uri
            continue

        # If no pattern matches, treat as single-end R1
        print(f"Warning: {uri} doesn't match R1/R2 pattern, treating as single-end R1", flush=True)
        groups[basename]['R1'] = uri

    # Build output - write TSV format where each line is tab-separated R1\tR2 or just R1
    with open('paired_fastqs.tsv', 'w') as f:
        for base_key, files in sorted(groups.items()):
            if files['R1'] and files['R2']:
                # Paired-end: R1\tR2
                f.write(f"{files['R1']}\t{files['R2']}\n")
            elif files['R1']:
                # Single-end: just R1
                f.write(f"{files['R1']}\n")
            elif files['R2']:
                # R2 without R1 (unusual, but handle it as single-end)
                print(f"Warning: Found R2 without R1 for {base_key}, treating as single-end", flush=True)
                f.write(f"{files['R2']}\n")

    print(f"Grouped {len(fastq_uris)} FASTQ files into {len(groups)} pairs", flush=True)
    CODE
  >>>

  output {
    Array[Array[String]] paired_fastqs = read_tsv("paired_fastqs.tsv")
  }

  runtime {
    docker: "python:slim"
    noAddress: true
    memory: "3 GB"
    cpu: 1
    disks: "local-disk ~{disk_size} HDD"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd1_v2_x2"
  }
}

task get_illumina_run_metadata {
  meta {
    description: "Extracts run-level metadata from Illumina RunInfo.xml using illumina illumina_metadata. Generates JSON with flowcell info, tile counts, and other run configuration. Sample-specific metadata is now produced by demux_fastqs."
  }

  input {
    File    runinfo_xml
    String? sequencing_center

    Int?   machine_mem_gb
    String docker = "broadinstitute/viral-ngs:3.0.31-core"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  parameter_meta {
    runinfo_xml: {
      description: "Illumina RunInfo.xml file describing the sequencing run configuration.",
      category: "required"
    }
    sequencing_center: {
      description: "Sequencing center name (default: derived from RunInfo.xml).",
      category: "advanced"
    }
  }

  Int disk_size = 50

  command <<<
    set -ex -o pipefail

    if [ -z "$TMPDIR" ]; then
      export TMPDIR=$(pwd)
    fi

    illumina --version | tee VERSION

    illumina illumina_metadata \
      --runinfo "~{runinfo_xml}" \
      ~{'--sequencing_center ' + sequencing_center} \
      --out_runinfo runinfo.json \
      --loglevel=DEBUG
  >>>

  output {
    File               runinfo_json     = "runinfo.json"
    Map[String,String] run_info         = read_json("runinfo.json")
    String             viralngs_version = read_string("VERSION")
  }

  runtime {
    docker: docker
    noAddress: no_address
    memory: "~{select_first([machine_mem_gb, 4])} GB"
    cpu: 1
    disks: "local-disk ~{disk_size} LOCAL"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd1_v2_x2"
  }
}

task validate_samplesheet {
  meta {
    description: "Enforce the viral-pipelines samplesheet schema and report which optional column groups are present. Fails fast -- before the demux scatter provisions any large VMs -- if a required column is missing or blank. Also reports barcode_2 / barcode_3 / SRA column presence, used to determine resource allocation for demultiplexing."
  }

  input {
    File   samplesheet
    String docker = "python:slim"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  parameter_meta {
    samplesheet: {
      description: "Tab-delimited samplesheet. viral-pipelines requires a non-empty 'sample', 'library_id_per_sample', and 'barcode_1' on every row; this is deliberately stricter than viral-ngs, which requires only 'sample' and 'barcode_1'. 'barcode_2' (dual index) is optional but all-or-nothing across rows, and is reported as has_barcode2. 'barcode_3' (inner/inline index) is optional and may be set on some rows but not others; it is reported as has_barcode3. The four SRA columns (library_strategy, library_source, library_selection, design_description) are optional and reported as has_sra_metadata.",
      category: "required"
    }
  }

  command <<<
    set -e -o pipefail
    python3 << 'CODE'
    import csv
    import sys

    # ---- why this is stricter than viral-ngs ----
    # viral-ngs' SampleSheet hard-requires only 'sample' and 'barcode_1'. It treats
    # 'library_id_per_sample' as optional and silently falls back to the bare sample
    # name when it is absent or blank. That is a reasonable contract for a demux
    # library, but viral-pipelines cannot live with it: we build library identifiers
    # ("{sample}.l{library_id_per_sample}"), SRA submission rows (tasks_ncbi.wdl
    # sra_meta_prep) and Terra data-table columns (tasks_terra.wdl) out of that
    # column. When it is missing, a run does not fail -- it silently emits malformed
    # library names like "SAMPLE.l.FLOWCELL.LANE" and blank SRA cells, which is far
    # worse than a crash. So we enforce our own tabular schema here, for pennies,
    # before the scatter provisions any large VMs.
    # Do NOT relax this back toward viral-ngs' contract.
    REQUIRED = ['sample', 'library_id_per_sample', 'barcode_1']

    # Near-miss header names, mapped to the canonical name they were probably meant
    # to be. Used only to add a hint to the error message.
    ALIASES = {
        'library_id':  'library_id_per_sample',
        'library':     'library_id_per_sample',
        'lib_id':      'library_id_per_sample',
        'libraryid':   'library_id_per_sample',
        'sample_name': 'sample',
        'sample_id':   'sample',
        'barcode1':    'barcode_1',
    }

    SRA_COLS = ['library_strategy', 'library_source', 'library_selection', 'design_description']

    def fail(*lines):
        for line in lines:
            print(line, file=sys.stderr)
        sys.exit(1)

    with open('~{samplesheet}', 'r') as f:
        reader = csv.DictReader(f, delimiter='\t')
        header = reader.fieldnames or []

        missing = [c for c in REQUIRED if c not in header]
        if missing:
            msg = [
                "ERROR: samplesheet is missing required column(s): %s" % ', '.join(missing),
                "",
                "  expected (required): %s" % ', '.join(REQUIRED),
                "  actual (found):      %s" % (', '.join(header) if header else '(no header row)'),
            ]
            for found in header:
                canonical = ALIASES.get(found.strip().lower())
                if canonical and canonical in missing:
                    msg += ["", "  hint: found '%s' - did you mean '%s'?" % (found, canonical)]
            fail(*msg)

        # One streaming pass: per-row required values, plus optional column groups.
        blanks = []
        n_rows = 0
        n_barcode2 = 0
        has_barcode3 = False
        for row in reader:
            n_rows += 1
            for col in REQUIRED:
                if not (row.get(col) or '').strip():
                    blanks.append((n_rows, row.get('sample') or '?', col))
            if (row.get('barcode_2') or '').strip():
                n_barcode2 += 1
            if (row.get('barcode_3') or '').strip():
                has_barcode3 = True

    if blanks:
        fail("ERROR: samplesheet has empty required value(s):",
             *["  row %d (sample=%s): %s is empty" % b for b in blanks])

    if not n_rows:
        fail("ERROR: samplesheet has a valid header but no data rows.")

    # barcode_2 is all-or-nothing: viral-ngs sets indexes=2 only when every row has
    # it, and raises "inconsistent single/double barcoding" on a mixture. Catching it
    # here costs a penny container instead of a large demux VM.
    if n_barcode2 and n_barcode2 != n_rows:
        fail("ERROR: inconsistent single/double barcoding: %d of %d rows have a non-empty barcode_2." % (n_barcode2, n_rows),
             "  barcode_2 must be populated for every sample, or omitted entirely.")

    outputs = {
        'has_barcode2.txt':     n_barcode2 == n_rows,
        'has_barcode3.txt':     has_barcode3,
        'has_sra_metadata.txt': all(c in header for c in SRA_COLS),
    }
    for filename, value in outputs.items():
        with open(filename, 'w') as out:
            out.write('true' if value else 'false')
    CODE
  >>>

  output {
    Boolean has_barcode2     = read_boolean("has_barcode2.txt")
    Boolean has_barcode3     = read_boolean("has_barcode3.txt")
    Boolean has_sra_metadata = read_boolean("has_sra_metadata.txt")
  }

  runtime {
    docker: docker
    noAddress: no_address
    memory: "1 GB"
    cpu: 1
  }
}

task demux_fastqs {
  meta {
    description: "Demultiplex DRAGEN FASTQ files to BAM files using illumina splitcode_demux_fastqs. Auto-detects whether to use splitcode (3-barcode) or direct FASTQ-to-BAM conversion (2-barcode)."
  }

  input {
    File   fastq_r1
    File?  fastq_r2
    File   samplesheet
    File   runinfo_xml

    # --- inner-barcode trim knobs (mirror task illumina_demux's splitcode pathway) ---
    Int     inner_barcode_trim_r1_right_of_barcode = 10
    Int     inner_barcode_predemux_trim_r1_3prime  = 18
    Int     inner_barcode_predemux_trim_r2_5prime  = 18
    Int     inner_barcode_predemux_trim_r2_3prime  = 18
    Int?    inner_barcode_predemux_trim_r1_5prime     # unset by illumina_demux; exposed for override
    Int?    inner_barcode_trim_r2_left_of_barcode     # unset by illumina_demux; exposed for override

    # --- fixed-length hard trim of the input FASTQs, applied before any demux (0 = no trim) ---
    Int     hard_trim_r1_5prime = 0
    Int     hard_trim_r1_3prime = 0
    Int     hard_trim_r2_5prime = 0
    Int     hard_trim_r2_3prime = 0

    String? sequencingCenter

    Int?    cpu
    Int?    machine_mem_gb
    Int     max_cpu = 32       # Maximum CPU cap for autoscaling (use 16 for 2-barcode, 64 for 3-barcode)
    Int     disk_size = 750
    String  docker = "broadinstitute/viral-ngs:3.0.31-core"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  # Calculate total input size for autoscaling
  Float fastq_r1_size = size(fastq_r1, "GB")
  Float fastq_r2_size = if defined(fastq_r2) then size(select_first([fastq_r2]), "GB") else 0.0
  Float total_fastq_size = fastq_r1_size + fastq_r2_size

  # Autoscale CPU based on input size, capped by max_cpu parameter
  # Linear scaling: 4 + (input_GB / 15) * 60, rounded to nearest multiple of 4
  # Use max_cpu to differentiate 2-barcode (16) vs 3-barcode (64) workloads
  Float        cpu_unclamped = 4.0 + (total_fastq_size / 15.0) * 60.0
  Float        max_cpu_float = max_cpu + 0.0
  Int          cpu_actual = select_first([cpu, floor(((if cpu_unclamped > max_cpu_float then max_cpu_float else cpu_unclamped) + 2.0) / 4.0) * 4])
  # Memory scales with CPU at 4x ratio (default), or use override
  Int          machine_mem_gb_actual = select_first([machine_mem_gb, cpu_actual * 4])

  parameter_meta {
    fastq_r1: {
      description: "R1 FASTQ file with DRAGEN-style headers containing barcodes.",
      category: "required"
    }
    fastq_r2: {
      description: "R2 FASTQ file (for paired-end sequencing). Optional for single-end data.",
      category: "optional"
    }
    samplesheet: {
      description: "TSV samplesheet with barcode columns. Presence of barcode_3 values triggers splitcode demux.",
      category: "required"
    }
    runinfo_xml: {
      description: "Illumina RunInfo.xml file. NOTE: run_date and flowcell_id are extracted from this file and cannot be overridden due to viral-core limitations. Feature request needed to expose these as CLI parameters.",
      category: "required"
    }
    inner_barcode_trim_r1_right_of_barcode: {
      description: "Additional bp to trim from R1 immediately after the inner barcode. Mirrors task illumina_demux's --trim_r1_right_of_barcode.",
      category: "advanced"
    }
    inner_barcode_predemux_trim_r1_3prime: {
      description: "Bp to trim from R1's 3' end before inner-barcode demux. Mirrors task illumina_demux's --predemux_trim_r1_3prime.",
      category: "advanced"
    }
    inner_barcode_predemux_trim_r2_5prime: {
      description: "Bp to trim from R2's 5' end before inner-barcode demux. Mirrors task illumina_demux's --predemux_trim_r2_5prime.",
      category: "advanced"
    }
    inner_barcode_predemux_trim_r2_3prime: {
      description: "Bp to trim from R2's 3' end before inner-barcode demux. Mirrors task illumina_demux's --predemux_trim_r2_3prime.",
      category: "advanced"
    }
    inner_barcode_predemux_trim_r1_5prime: {
      description: "Bp to trim from R1's 5' end before inner-barcode demux. Not set by task illumina_demux; unset here by default (no trim applied).",
      category: "advanced"
    }
    inner_barcode_trim_r2_left_of_barcode: {
      description: "Additional bp to trim from R2 immediately before the inner barcode. Not set by task illumina_demux; unset here by default (no trim applied).",
      category: "advanced"
    }
    hard_trim_r1_5prime: {
      description: "Fixed number of bp to remove from the 5' end of every R1 read before any demux (e.g. a primer of known length). Applied with BBTools reformat.sh to the input FASTQ in both 2-barcode and 3-barcode modes; in 3-barcode mode this happens before splitcode, so trimming R1's 5' end would remove the inline barcode (use the inner_barcode_* inputs instead). Reads no longer than the trim are kept as 1bp so pairs stay intact. Requires standard 4-line FASTQ. Default 0 (no trim).",
      category: "advanced"
    }
    hard_trim_r1_3prime: {
      description: "Fixed number of bp to remove from the 3' end of every R1 read before any demux (e.g. a primer of known length). Applied with BBTools reformat.sh to the input FASTQ in both 2-barcode and 3-barcode modes; in 3-barcode mode this happens before splitcode, so trimming R1's 5' end would remove the inline barcode (use the inner_barcode_* inputs instead). Reads no longer than the trim are kept as 1bp so pairs stay intact. Requires standard 4-line FASTQ. Default 0 (no trim).",
      category: "advanced"
    }
    hard_trim_r2_5prime: {
      description: "Fixed number of bp to remove from the 5' end of every R2 read before any demux (e.g. a primer of known length). Applied with BBTools reformat.sh to the input FASTQ in both 2-barcode and 3-barcode modes; in 3-barcode mode this happens before splitcode, so trimming R1's 5' end would remove the inline barcode (use the inner_barcode_* inputs instead). Reads no longer than the trim are kept as 1bp so pairs stay intact. Requires standard 4-line FASTQ. Default 0 (no trim).",
      category: "advanced"
    }
    hard_trim_r2_3prime: {
      description: "Fixed number of bp to remove from the 3' end of every R2 read before any demux (e.g. a primer of known length). Applied with BBTools reformat.sh to the input FASTQ in both 2-barcode and 3-barcode modes; in 3-barcode mode this happens before splitcode, so trimming R1's 5' end would remove the inline barcode (use the inner_barcode_* inputs instead). Reads no longer than the trim are kept as 1bp so pairs stay intact. Requires standard 4-line FASTQ. Default 0 (no trim).",
      category: "advanced"
    }
  }

  # Derive base name from fastq_r1 for output file naming
  String fastq_basename = basename(basename(basename(fastq_r1, ".gz"), ".fastq"), ".fq")

  Boolean hard_trim_r1 = hard_trim_r1_5prime + hard_trim_r1_3prime > 0
  Boolean hard_trim_r2 = defined(fastq_r2) && hard_trim_r2_5prime + hard_trim_r2_3prime > 0

  command <<<
    set -ex -o pipefail

    if [ -z "$TMPDIR" ]; then
      export TMPDIR=$(pwd)
    fi

    illumina --version | tee VERSION

    # Optional fixed-length hard trim of the input FASTQs, before any demux.
    # Trimmed copies keep their original basenames: viral-ngs parses pool and lane from the filename.
    hard_trim_fastq() {
      local in_fq="$1" trim_5prime="$2" trim_3prime="$3"
      local out_fq="trimmed/$(basename "$in_fq")"
      mkdir -p trimmed
      # ftl=N (forcetrimleft, 0-based) drops the first N bases; ftr2=N drops the last N.
      # minlength=0 keeps reads no longer than the trim (as 1bp) instead of dropping them,
      # so R1/R2 stay paired. qin/qout pinned so quality encoding is never auto-guessed.
      reformat.sh -Xmx2g in="$in_fq" out="$out_fq" ftl="$trim_5prime" ftr2="$trim_3prime" \
        minlength=0 qin=33 qout=33 overwrite=t 2>&1 | tee "$out_fq.log" >&2
      local n_in n_out
      n_in=$(awk '$1=="Input:" {print $2}' "$out_fq.log")
      n_out=$(awk '$1=="Output:" {print $2}' "$out_fq.log")
      if [ -z "$n_in" ] || [ "$n_in" != "$n_out" ]; then
        echo "ERROR: hard trim of $in_fq changed the read count ($n_in in, $n_out out)" >&2
        exit 1
      fi
    }

    FASTQ_R1="~{fastq_r1}"
    FASTQ_R2="~{default='' fastq_r2}"
    if ~{true='true' false='false' hard_trim_r1}; then
      hard_trim_fastq "$FASTQ_R1" ~{hard_trim_r1_5prime} ~{hard_trim_r1_3prime}
      FASTQ_R1="trimmed/$(basename "$FASTQ_R1")"
    fi
    if ~{true='true' false='false' hard_trim_r2}; then
      hard_trim_fastq "$FASTQ_R2" ~{hard_trim_r2_5prime} ~{hard_trim_r2_3prime}
      FASTQ_R2="trimmed/$(basename "$FASTQ_R2")"
    fi

    # sequencingCenter comes from run metadata: pass it through a file, never as script text
    SEQ_CENTER_ARGS=()
    if ~{defined(sequencingCenter)}; then
      SEQ_CENTER_ARGS=(--sequencing_center "$(< "~{write_lines(select_all([sequencingCenter]))}")")
    fi

    illumina splitcode_demux_fastqs \
      --fastq_r1 "$FASTQ_R1" \
      ${FASTQ_R2:+--fastq_r2 "$FASTQ_R2"} \
      --samplesheet "~{samplesheet}" \
      --runinfo "~{runinfo_xml}" \
      "${SEQ_CENTER_ARGS[@]}" \
      ~{'--trim_r1_right_of_barcode ' + inner_barcode_trim_r1_right_of_barcode} \
      ~{'--predemux_trim_r1_3prime '  + inner_barcode_predemux_trim_r1_3prime} \
      ~{'--predemux_trim_r2_5prime '  + inner_barcode_predemux_trim_r2_5prime} \
      ~{'--predemux_trim_r2_3prime '  + inner_barcode_predemux_trim_r2_3prime} \
      ~{'--predemux_trim_r1_5prime '  + inner_barcode_predemux_trim_r1_5prime} \
      ~{'--trim_r2_left_of_barcode '  + inner_barcode_trim_r2_left_of_barcode} \
      --outdir . \
      --append_run_id \
      --out_meta_by_sample "~{fastq_basename}-meta_by_sample.json" \
      --out_meta_by_filename "~{fastq_basename}-meta_by_filename.json" \
      --loglevel=DEBUG

    # Workaround: create empty JSON files if Python code didn't produce them (zero-read FASTQs)
    # This ensures WDL output declarations always have valid files to reference
    if [ ! -f "~{fastq_basename}-meta_by_sample.json" ]; then
      echo "{}" > "~{fastq_basename}-meta_by_sample.json"
    fi
    if [ ! -f "~{fastq_basename}-meta_by_filename.json" ]; then
      echo "{}" > "~{fastq_basename}-meta_by_filename.json"
    fi

    # Log performance metrics after splitcode demux
    echo "=== Performance metrics after splitcode_demux_fastqs ===" >&2
    echo "Timestamp: $(date -u +%Y-%m-%dT%H:%M:%S)" >&2
    echo "Uptime (seconds): $(cat /proc/uptime | cut -f 1 -d ' ')" >&2
    echo "Load average (1/5/15 min): $(cat /proc/loadavg | cut -f 1-3 -d ' ')" >&2
    echo "Memory usage (bytes): $(if [ -f /sys/fs/cgroup/memory.peak ]; then cat /sys/fs/cgroup/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.peak ]; then cat /sys/fs/cgroup/memory/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.max_usage_in_bytes ]; then cat /sys/fs/cgroup/memory/memory.max_usage_in_bytes; else echo "0"; fi)" >&2
    echo "=======================================================" >&2

    # Count output BAMs
    ls -lh *.bam || echo "No BAM files found"

    # Initialize read counts file (empty in case no BAMs are created)
    touch read_counts.txt

    # Collect read counts for output BAMs
    if ls *.bam 1> /dev/null 2>&1; then
      for bam in *.bam; do
        samtools view -c "$bam" >> read_counts.txt
      done
    fi

    cat /proc/uptime | cut -f 1 -d ' ' > UPTIME_SEC
    cat /proc/loadavg | cut -f 3 -d ' ' > LOAD_15M
    set +o pipefail
    { if [ -f /sys/fs/cgroup/memory.peak ]; then cat /sys/fs/cgroup/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.peak ]; then cat /sys/fs/cgroup/memory/memory.peak; elif [ -f /sys/fs/cgroup/memory/memory.max_usage_in_bytes ]; then cat /sys/fs/cgroup/memory/memory.max_usage_in_bytes; else echo "0"; fi; } > MEM_BYTES
  >>>

  output {
    Array[File] output_bams           = glob("*.bam")
    Array[Int]  read_counts           = read_lines("read_counts.txt")
    File        demux_metrics         = "demux_metrics_picard-style.txt"
    File        meta_by_sample_json   = "~{fastq_basename}-meta_by_sample.json"
    File        meta_by_filename_json = "~{fastq_basename}-meta_by_filename.json"
    Int         max_ram_gb            = ceil(read_float("MEM_BYTES")/1000000000)
    Int         runtime_sec           = ceil(read_float("UPTIME_SEC"))
    Int         cpu_load_15min        = ceil(read_float("LOAD_15M"))
    String      viralngs_version      = read_string("VERSION")
  }

  runtime {
    docker: docker
    noAddress: no_address
    memory: "~{machine_mem_gb_actual} GB"
    cpu: cpu_actual
    disks: "local-disk ~{disk_size} LOCAL"
    disk: "~{disk_size} GB" # TES
    dx_instance_type: "mem1_ssd1_v2_x16"
    preemptible: 0  # this is the very first operation before scatter, so let's get it done quickly & reliably
  }
}


task merge_demux_metrics {
  meta {
    description: "Merge multiple Picard-style demux metrics files into a single TSV using illumina merge_demux_metrics."
  }

  input {
    Array[File]+ metrics_files
    String       output_filename = "merged_demux_metrics.txt"
    String       docker = "broadinstitute/viral-ngs:3.0.31-core"
  }

  # No external IP when the image is pullable without internet: Docker Hub (Terra pulls it via
  # mirror.gcr.io) or a Google registry. Other registries (quay.io, ghcr.io, ...) need an external IP.
  Boolean no_address = sub(docker, "^([^/.:]+(:[^/]*)?$|[^/.:]+/|(docker[.]io|index[.]docker[.]io|registry-1[.]docker[.]io|([a-z0-9-]+[.])?gcr[.]io|[a-z0-9-]+-docker[.]pkg[.]dev)/)", "") != docker

  parameter_meta {
    metrics_files: {
      description: "Array of Picard-style demux metrics TSV files to merge.",
      category: "required"
    }
    output_filename: {
      description: "Name for the merged output metrics file.",
      category: "optional"
    }
  }

  command <<<
    set -ex -o pipefail
    illumina --version | tee VERSION
    illumina merge_demux_metrics \
      ~{sep=' ' metrics_files} \
      ~{output_filename} \
      --loglevel=DEBUG
  >>>

  output {
    File   merged_metrics   = output_filename
    String viralngs_version = read_string("VERSION")
  }

  runtime {
    docker: docker
    noAddress: no_address
    memory: "4 GB"
    cpu: 2
    disks: "local-disk 50 HDD"
    disk: "50 GB"
    dx_instance_type: "mem1_ssd1_v2_x2"
  }
}


task merge_sample_metadata {
  meta {
    description: "Merge multiple sample metadata JSON files from scattered demux_fastqs calls into single consolidated JSON files."
  }

  input {
    Array[File]+ meta_by_sample_jsons
    Array[File]+ meta_by_filename_jsons
    String       out_meta_by_sample   = "merged_meta_by_sample.json"
    String       out_meta_by_filename = "merged_meta_by_filename.json"
  }

  parameter_meta {
    meta_by_sample_jsons: {
      description: "Array of meta_by_sample.json files from scattered demux_fastqs calls.",
      category: "required"
    }
    meta_by_filename_jsons: {
      description: "Array of meta_by_filename.json files from scattered demux_fastqs calls.",
      category: "required"
    }
  }

  command <<<
    python3 << CODE
    import json

    # Merge meta_by_sample JSONs
    merged_by_sample = {}
    for fpath in '~{sep="," meta_by_sample_jsons}'.split(','):
        with open(fpath.strip(), 'r') as f:
            data = json.load(f)
            merged_by_sample.update(data)

    with open('~{out_meta_by_sample}', 'w') as f:
        json.dump(merged_by_sample, f, indent=2)

    # Merge meta_by_filename JSONs
    merged_by_filename = {}
    for fpath in '~{sep="," meta_by_filename_jsons}'.split(','):
        with open(fpath.strip(), 'r') as f:
            data = json.load(f)
            merged_by_filename.update(data)

    with open('~{out_meta_by_filename}', 'w') as f:
        json.dump(merged_by_filename, f, indent=2)

    print(f"Merged {len(merged_by_sample)} samples and {len(merged_by_filename)} filenames")
    CODE
  >>>

  output {
    File merged_meta_by_sample   = out_meta_by_sample
    File merged_meta_by_filename = out_meta_by_filename
  }

  runtime {
    docker: "python:3.10-slim"
    noAddress: true
    memory: "2 GB"
    cpu: 1
    disks: "local-disk 50 HDD"
    disk: "50 GB"
    dx_instance_type: "mem1_ssd1_v2_x2"
  }
}
