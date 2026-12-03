version 1.0

#######################################################
# This pipeline calls small variants using DeepVariant.
#######################################################

import "../../structs/Structs.wdl"

task Pepper {

    meta {
        description: "A 1-stop shop task offered by Pepper for ONT data."
    }

    parameter_meta {
        bam: "The input bam file."
        bai: "The input bam index file."
        ref_fasta: "The reference fasta file."
        ref_fasta_fai: "The reference fasta index file."
        model: "Model to uses"
        phase_and_tag: "having this turned off means phased VCF and haplotagged BAM will not be output."
        threads: "The number of threads to use."
        memory: "The amount of memory to use."
        # when running large scale workflows, we sometimes see errors like the following
        #   A resource limit has delayed the operation: generic::resource_exhausted: allocating: selecting resources: selecting region and zone:
        #   no available zones: 2763 LOCAL_SSD_TOTAL_GB (738/30000 available) usage too high
        zones: "select which zone (GCP) to run this task"
        runtime_attr_override: "override the default runtime attributes"
    }

    input {
        File bam
        File bai

        File ref_fasta
        File ref_fasta_fai

        String model
        # read-haplotaging desired or not
        Boolean phase_and_tag
        # appended verbatim after --<model>; e.g. R9 gVCF fix:
        # "--dv_model /opt/dv_models/ont_deepvariant_vc/dv_ont_r9_guppy5_sup_vc_model_indel --dv_alt_aligned_pileup rows"
        String pmdv_extra_args = ""

        Int threads
        Int memory

        Boolean use_gpu = false
        String zones = "us-central1-b us-central1-c"

        RuntimeAttr? runtime_attr_override
    }

    Int bam_sz = ceil(size(bam, "GB"))
    Boolean is_big_bam = bam_sz > 100
    Int inflation_factor = if (is_big_bam) then 10 else 5
    Int minimal_disk = 100
	Int disk_size = if inflation_factor * bam_sz > minimal_disk then inflation_factor * bam_sz else minimal_disk

    String output_root = "/mnt/disks/cromwell_root/pepper_output"

    String prefix = basename(bam, ".bam") + ".deepvariant_pepper"

    command <<<
        # avoid the infamous pipefail 141 https://stackoverflow.com/questions/19120263
        set -eux
        SM=$(samtools view -H ~{bam} | grep -m1 '^@RG' | sed 's/\t/\n/g' | grep '^SM:' | sed 's/SM://g')

        set -euxo pipefail

        touch ~{bai}
        num_core=$(cat /proc/cpuinfo | awk '/^processor/{print $3}' | wc -l)

        mkdir -p "~{output_root}"

        run_pepper_margin_deepvariant \
            call_variant \
            -b ~{bam} \
            -f ~{ref_fasta} \
            -t "${num_core}" \
            -s "${SM}" \
            -o "~{output_root}" \
            -p "~{prefix}" \
            --gvcf \
            ~{true="--phased_output" false=" " phase_and_tag} \
            --"~{model}" ~{pmdv_extra_args} || (echo "PEPPER failed" > 'pepper_failed.txt')

        df -h .
        find "~{output_root}/" -print | sed -e 's;[^/]*/;|____;g;s;____|; |;g' \
        > "~{output_root}/dir_structure.txt"

        if [[ -f "~{output_root}/intermediate_files/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam" ]]; then
            mv "~{output_root}/intermediate_files/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam" \
               "~{output_root}/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam"
            mv "~{output_root}/intermediate_files/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam.bai" \
               "~{output_root}/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam.bai"
        fi
        if [[ -f pepper_failed.txt ]]; then
            exit 1
        fi
    >>>

    output {
        # helpful for debugging
        File output_dir_structure = "~{output_root}/dir_structure.txt"

        File VCF        = "~{output_root}/~{prefix}.vcf.gz"
        File VCF_tbi    = "~{output_root}/~{prefix}.vcf.gz.tbi"

        File gVCF       = "~{output_root}/~{prefix}.g.vcf.gz"
        File gVCF_tbi   = "~{output_root}/~{prefix}.g.vcf.gz.tbi"

        # available only when phasing is requested
        File? phasedVCF  = "~{output_root}/~{prefix}.phased.vcf.gz"
        File? phasedtbi  = "~{output_root}/~{prefix}.phased.vcf.gz.tbi"

        File? hap_tagged_bam = "~{output_root}/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam"
        File? hap_tagged_bai = "~{output_root}/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam.bai"
        File? phaseset_bed = "~{output_root}/~{prefix}.phaseset.bed"

        # maybe less useful
        File visual_report_html = "~{output_root}/~{prefix}.visual_report.html"
    }

    #########################
    RuntimeAttr default_attr = object {
        cpu_cores:          threads,
        mem_gb:             memory,
        disk_gb:            disk_size,
        boot_disk_gb:       50,
        preemptible_tries:  0,  # each Pepper shard runs ~4.5h; at that length preemption is
                                # frequent, and a reclaim discards the whole partial run then
                                # falls back to on-demand anyway. Non-preemptible is cheaper
                                # and ~2x faster wall-clock here. (was 1)
        max_retries:        0,
        docker:             "kishwars/pepper_deepvariant:r0.8" + if use_gpu then "-gpu" else ""
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:                    select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:                 select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " +  select_first([runtime_attr.disk_gb,           default_attr.disk_gb]) + " HDD"
        zones: zones
        bootDiskSizeGb:         select_first([runtime_attr.boot_disk_gb,      default_attr.boot_disk_gb])
        preemptible:            select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:             select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:                 select_first([runtime_attr.docker,            default_attr.docker])
    }
}

task PepperPredefinedVM {

    meta {
        description: "Same as Pepper, but on a predefined GCE machine type (e.g. c3d-highcpu-16) instead of a custom N1 shape. Command block must stay identical to Pepper's."
    }

    parameter_meta {
        machine_type: "Predefined GCE machine type, passed to Cromwell's predefinedMachineType; it sets vCPUs and memory, so cpu/memory are not set here (as in WARP's BEAGLE task). PMDV uses every core it sees."
        pmdv_extra_args: "appended verbatim after --<model>"
        zones: "select which zone (GCP) to run this task"
        runtime_attr_override: "override the default runtime attributes; cpu_cores and mem_gb are ignored (the machine type sets them)"
    }

    input {
        File bam
        File bai

        File ref_fasta
        File ref_fasta_fai

        String model
        # read-haplotaging desired or not
        Boolean phase_and_tag
        String pmdv_extra_args = ""

        String machine_type
        String zones = "us-central1-a us-central1-b us-central1-c us-central1-f"

        RuntimeAttr? runtime_attr_override
    }

    Int bam_sz = ceil(size(bam, "GB"))
    Boolean is_big_bam = bam_sz > 100
    Int inflation_factor = if (is_big_bam) then 10 else 5
    Int minimal_disk = 100
    Int disk_size = if inflation_factor * bam_sz > minimal_disk then inflation_factor * bam_sz else minimal_disk

    String output_root = "/mnt/disks/cromwell_root/pepper_output"

    String prefix = basename(bam, ".bam") + ".deepvariant_pepper"

    command <<<
        # avoid the infamous pipefail 141 https://stackoverflow.com/questions/19120263
        set -eux
        SM=$(samtools view -H ~{bam} | grep -m1 '^@RG' | sed 's/\t/\n/g' | grep '^SM:' | sed 's/SM://g')

        set -euxo pipefail

        touch ~{bai}
        num_core=$(cat /proc/cpuinfo | awk '/^processor/{print $3}' | wc -l)

        mkdir -p "~{output_root}"

        run_pepper_margin_deepvariant \
            call_variant \
            -b ~{bam} \
            -f ~{ref_fasta} \
            -t "${num_core}" \
            -s "${SM}" \
            -o "~{output_root}" \
            -p "~{prefix}" \
            --gvcf \
            ~{true="--phased_output" false=" " phase_and_tag} \
            --"~{model}" ~{pmdv_extra_args} || (echo "PEPPER failed" > 'pepper_failed.txt')

        df -h .
        find "~{output_root}/" -print | sed -e 's;[^/]*/;|____;g;s;____|; |;g' \
        > "~{output_root}/dir_structure.txt"

        if [[ -f "~{output_root}/intermediate_files/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam" ]]; then
            mv "~{output_root}/intermediate_files/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam" \
               "~{output_root}/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam"
            mv "~{output_root}/intermediate_files/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam.bai" \
               "~{output_root}/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam.bai"
        fi
        if [[ -f pepper_failed.txt ]]; then
            exit 1
        fi
    >>>

    output {
        # helpful for debugging
        File output_dir_structure = "~{output_root}/dir_structure.txt"

        File VCF        = "~{output_root}/~{prefix}.vcf.gz"
        File VCF_tbi    = "~{output_root}/~{prefix}.vcf.gz.tbi"

        File gVCF       = "~{output_root}/~{prefix}.g.vcf.gz"
        File gVCF_tbi   = "~{output_root}/~{prefix}.g.vcf.gz.tbi"

        # available only when phasing is requested
        File? phasedVCF  = "~{output_root}/~{prefix}.phased.vcf.gz"
        File? phasedtbi  = "~{output_root}/~{prefix}.phased.vcf.gz.tbi"

        File? hap_tagged_bam = "~{output_root}/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam"
        File? hap_tagged_bai = "~{output_root}/MARGIN_PHASED.PEPPER_SNP_MARGIN.haplotagged.bam.bai"
        File? phaseset_bed = "~{output_root}/~{prefix}.phaseset.bed"

        # maybe less useful
        File visual_report_html = "~{output_root}/~{prefix}.visual_report.html"
    }

    #########################
    RuntimeAttr default_attr = object {
        disk_gb:            disk_size,
        boot_disk_gb:       50,
        preemptible_tries:  3,  # spot by default: C3D spot is ~0.24x on-demand, and after the
                                # spot tries Cromwell falls back to on-demand on the same type.
                                # Set 0 via runtime_attr_override to run on-demand throughout.
        max_retries:        0,
        docker:             "kishwars/pepper_deepvariant:r0.8"
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        predefinedMachineType:  machine_type
        # SSD: C3D and other newer families cannot attach pd-standard (HDD)
        disks: "local-disk " +  select_first([runtime_attr.disk_gb,           default_attr.disk_gb]) + " SSD"
        zones: zones
        bootDiskSizeGb:         select_first([runtime_attr.boot_disk_gb,      default_attr.boot_disk_gb])
        preemptible:            select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:             select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:                 select_first([runtime_attr.docker,            default_attr.docker])
    }
}
