version 1.0

import "../../../tasks/VariantCalling/GLNexus.wdl" as GLNexus
import "../../../tasks/Utility/Hail.wdl" as Hail
import "../../../tasks/Utility/Finalize.wdl" as FF

workflow LRJointCallGVCFs {

    meta {
        description: "A workflow that performs joint calling on gVCFs (usually from DeepVariant) using GLNexus. Each input gVCF is first cleaned (see DropNoCallRecords): FILTER=NoCall records, which carry a malformed FORMAT/PL vector in R9/PEPPER-Margin-DeepVariant gVCFs that makes GLnexus abort, are dropped, and so are the stacked zero-depth filler reference blocks that sharded gVCFs carry, which otherwise make GLnexus emit GQ 1 / DP 0 for every hom-ref genotype."
    }
    parameter_meta {
        gvcfs:                "GCS paths to gVCF files"
        tbis:                 "GCS paths to gVCF tbi files"
        ref_map_file:         "table indicating reference sequence and auxillary file locations"
        prefix:               "prefix for output joint-called gVCF and tabix index"
        gcs_out_root_dir:     "GCS bucket to store the reads, variants, and metrics files"
        drop_nocall_records:  "if true (default), strip FILTER=NoCall records from each input gVCF before joint calling. Required for R9/PEPPER-Margin-DeepVariant (DeepVariant 1.3.0) gVCFs, whose NoCall <*> sites have a one-short PL vector that trips GLnexus' `PL vector length N, expected M` check. Lossless (those records are GT=./., AD=0,0,0; the sample falls back to its reference band)."
        drop_zero_depth_filler_blocks: "if true (default), also drop the stacked zero-depth filler reference blocks from each input gVCF (applies only when drop_nocall_records is true, which runs the cleaning step). Without this, GLnexus emits GQ 1 / DP 0 for every hom-ref genotype in sharded gVCFs. See DropNoCallRecords."
        convert_to_hail_mt:   "if true, also convert the joint-called gVCF to a Hail MatrixTable under the output directory (default false; joint_mt is then empty)."
        glnexus_machine_type: "optional predefined GCE machine type for the per-contig GLnexus step, e.g. c3d-standard-60 (spot first, then on-demand). Unset (default): the custom N1 shape (64 cores, on-demand), as before. Same glnexus_cli command either way; see GLNexus.CallPredefinedVM."
    }

    input {
        Array[File] gvcfs
        Array[File] tbis
        File ref_map_file

        String prefix

        String gcs_out_root_dir

        Boolean drop_nocall_records = true
        Boolean drop_zero_depth_filler_blocks = true
        Boolean convert_to_hail_mt = false

        String? glnexus_machine_type
    }

    String outdir = sub(gcs_out_root_dir, "/$", "") + "/JointCallGVCFs/~{prefix}"

    Map[String, String] ref_map = read_map(ref_map_file)

    # Clean each input gVCF: drop FILTER=NoCall records whose malformed PL vector
    # would abort GLnexus, and (by default) the stacked zero-depth filler blocks
    # that would otherwise give every hom-ref genotype GQ 1 / DP 0. See DropNoCallRecords.
    if (drop_nocall_records) {
        scatter (i in range(length(gvcfs))) {
            call DropNoCallRecords {
                input:
                    gvcf = gvcfs[i],
                    tbi = tbis[i],
                    idx = i,
                    drop_zero_depth_filler_blocks = drop_zero_depth_filler_blocks
            }
        }
    }
    Array[File] jc_gvcfs = select_first([DropNoCallRecords.clean_gvcf, gvcfs])
    Array[File] jc_tbis  = select_first([DropNoCallRecords.clean_tbi,  tbis])

    # Gather across multiple input gVCFs
    call GLNexus.JointCall {
        input:
            gvcfs = jc_gvcfs,
            tbis = jc_tbis,
            dict = ref_map['dict'],
            prefix = prefix,
            call_machine_type = glnexus_machine_type
    }

    if (convert_to_hail_mt) {
        call Hail.ConvertToHailMT {
            input:
                gvcf = JointCall.joint_gvcf,
                tbi = JointCall.joint_gvcf_tbi,
                prefix = prefix,
                outdir = outdir
        }
    }

    # Finalize
    call FF.FinalizeToFile as FinalizeGVCF { input: outdir = outdir, file = JointCall.joint_gvcf }
    call FF.FinalizeToFile as FinalizeTBI { input: outdir = outdir, file = JointCall.joint_gvcf_tbi }

    ##########
    # store the results into designated bucket
    ##########

    output {
        File joint_gvcf = FinalizeGVCF.gcs_path
        File joint_gvcf_tbi = FinalizeTBI.gcs_path
        String? joint_mt = ConvertToHailMT.gcs_path
    }
}

task DropNoCallRecords {

    meta {
        description: "Clean a (PEPPER-Margin-)DeepVariant gVCF before GLnexus. (1) Remove FILTER=NoCall records. At <*> multiallelic NoCall sites, DeepVariant 1.3.0 emits a FORMAT/PL vector one entry short of the allele count (e.g. length 5 where 3 alleles need 6), which makes GLnexus abort with 'genotyper: unexpected result when fetching record FORMAT field ... PL vector length N, expected M' once such a site is unified across the cohort. These records are uncalled (GT=./., AD=0,0,0), so dropping them is lossless: the sample falls back to its underlying reference band at those positions. Ref: GLnexus issue #287. Verified end-to-end against a reproduced failure. (2) If drop_zero_depth_filler_blocks, remove the stacked zero-depth filler reference blocks: a sharded gVCF is a concatenation of per-shard gVCFs, and each shard writes no-coverage reference blocks (non-alt GT, GQ 1, MIN_DP 0) over the regions it doesn't own, so every position carries several byte-identical copies on top of the real record. GLnexus then takes hom-ref GQ/DP from those fillers (GQ 1, DP 0 for every hom-ref call). The filter drops, per position, every record that is a non-alt MIN_DP=0 block appearing as two or more identical lines; real records are never identical to the fillers. Same program as remove_duplicate_zero_depth_reference_blocks in talkowski-lab/lr-pipeline GLNexus.wdl. Tested on R9 PMDV gVCFs: identical sites and genotypes, hom-ref GQ median 1 -> 50, DP 0 -> 34."
    }

    parameter_meta {
        gvcf: "input gVCF to filter"
        tbi:  "index for the input gVCF"
        idx:  "scatter index; used only to build a short, unique output basename (see out_prefix)"
        drop_zero_depth_filler_blocks: "also drop stacked zero-depth filler reference blocks (see meta)"
    }

    input {
        File gvcf
        File tbi
        Int idx
        Boolean drop_zero_depth_filler_blocks = true

        Int cpu = 2
        Int mem_gb = 4
    }

    # GLnexus builds a per-input "dataset name" from the sharded file name
    # (ShardVCFByRanges: "<contig-index>.<this-basename>.locus_<range>") and rejects
    # any that exceeds 100 chars (GLnexus regex_id, src/types.cc). Emit a short,
    # unique basename ("s<scatter-index>") so the dataset name stays under the cap.
    # Per-sample identity is unaffected: GLnexus reads sample names from the gVCF
    # header (untouched here), not from the file/dataset name.
    String out_prefix = "s~{idx}"
    Int disk_size = 10 + 2*ceil(size(gvcf, "GB"))

    command <<<
        set -euxo pipefail

        # Exclude only records whose FILTER is exactly NoCall (empirically a perfect
        # 1:1 with the malformed-PL records; GT=./. alone would also drop well-formed
        # RefCall bands, so filter on FILTER, not GT).
        if [[ "~{drop_zero_depth_filler_blocks}" == "true" ]]; then
            # Drop the stacked zero-depth filler blocks (see meta). The program prints
            # "Removed N duplicate zero-depth non-alt gVCF records" to stderr.
            cat > drop_fillers.awk <<'AWK'
        BEGIN { removed_count = 0 }
        function clear_group(    i) {
            for (i = 1; i <= row_count; i++) delete rows[i]
            for (i in duplicate_count) delete duplicate_count[i]
            for (i in removable) delete removable[i]
            row_count = 0
        }
        function flush_group(    i, line) {
            for (i = 1; i <= row_count; i++) {
                line = rows[i]
                if (removable[line] && duplicate_count[line] > 1) {
                    removed_count++
                } else {
                    print line
                }
            }
        }
        function is_removable_record(    format_fields, sample_fields, field_count, sample_count, i, gt_index, min_dp_index, gt) {
            field_count = split($9, format_fields, ":")
            gt_index = 0
            min_dp_index = 0
            for (i = 1; i <= field_count; i++) {
                if (format_fields[i] == "GT") gt_index = i
                if (format_fields[i] == "MIN_DP") min_dp_index = i
            }
            if (gt_index == 0 || min_dp_index == 0 || NF < 10) return 0
            sample_count = split($10, sample_fields, ":")
            if (sample_count < gt_index || sample_count < min_dp_index) return 0
            gt = sample_fields[gt_index]
            return sample_fields[min_dp_index] == "0" && gt ~ /^(0|\.)([\/|](0|\.))*$/
        }
        /^#/ { print; next }
        {
            coordinate = $1 SUBSEP $2
            if (row_count > 0 && coordinate != current_coordinate) {
                flush_group()
                clear_group()
            }
            current_coordinate = coordinate
            rows[++row_count] = $0
            duplicate_count[$0]++
            if (is_removable_record()) removable[$0] = 1
        }
        END {
            if (row_count > 0) flush_group()
            print "Removed " removed_count " duplicate zero-depth non-alt gVCF records" > "/dev/stderr"
        }
        AWK
            bcftools view --threads ~{cpu} -e 'FILTER="NoCall"' ~{gvcf} \
                | awk -F'\t' -f drop_fillers.awk \
                | bgzip -@ ~{cpu} > "~{out_prefix}.g.vcf.gz"
        else
            bcftools view --threads ~{cpu} -e 'FILTER="NoCall"' -O z -o "~{out_prefix}.g.vcf.gz" ~{gvcf}
        fi
        bcftools index --tbi --force "~{out_prefix}.g.vcf.gz"
    >>>

    output {
        File clean_gvcf = "~{out_prefix}.g.vcf.gz"
        File clean_tbi  = "~{out_prefix}.g.vcf.gz.tbi"
    }

    runtime {
        cpu:                    cpu
        memory:                 mem_gb + " GiB"
        disks: "local-disk " +  disk_size + " SSD"
        bootDiskSizeGb:         10
        preemptible:            1
        maxRetries:             0
        docker:                 "us.gcr.io/broad-dsp-lrma/lr-basic:0.1.1"
    }
}
