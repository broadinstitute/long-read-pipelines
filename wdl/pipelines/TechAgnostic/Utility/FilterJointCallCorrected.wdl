version 1.0

import "../../../tasks/Utility/VariantUtils.wdl" as VARUTIL

workflow FilterJointCallCorrected {

    meta {
        description: "Applies corrected allele-aware filtering to each per-chromosome VCF of a joint call, in parallel. For every input VCF: PASS/QUAL site filter, GQ/DP genotype masking to missing, multiallelic split with spanning-deletion-aware genotype handling (norm --multi-overlaps .), per-allele AC cut (drops rare co-alleles, never sites), rejoin, strict biallelic output. Optionally subsets to a sample list before filtering so allele counts and missingness reflect the kept cohort. Replaces site-level 'view -m2 -M2 -v snps' style filtering, which deletes common alleles (e.g. pfcrt K76T/M74I) and fabricates reference calls for deletion carriers."

        outputs: {
            filtered_vcfs:        "Filtered, biallelic-SNP VCF per input chromosome (same order as input vcfs)",
            filtered_vcf_indices: "Tabix index per filtered VCF (same order)"
        }
    }

    parameter_meta {
        vcfs:          "Per-chromosome joint-called VCFs to filter (bgzipped)"
        ref_fasta:     "Reference FASTA the VCFs were called against"
        ref_fasta_fai: "FASTA index (.fai) for ref_fasta"
        sample_list:   "Optional file of sample IDs (one per line) to subset to before filtering (e.g. Gambian QC-pass samples)"
        min_qual:      "Minimum site QUAL"
        min_gq:        "Genotypes with FMT/GQ below this are set to missing"
        min_dp:        "Genotypes with FMT/DP below this are set to missing"
        max_missing:   "Maximum fraction of missing genotypes per site after masking"
        min_ac:        "Minimum per-allele AC for an ALT allele to be kept"
    }

    input {
        Array[File] vcfs
        File ref_fasta
        File ref_fasta_fai
        File? sample_list

        Int min_qual = 20
        Int min_gq = 20
        Int min_dp = 10
        Float max_missing = 0.80
        Int min_ac = 10
    }

    scatter (vcf in vcfs) {
        String prefix = basename(vcf, ".vcf.gz")

        call VARUTIL.FilterJointCallVcf as t_01_FilterChromosome {
            input:
                vcf           = vcf,
                ref_fasta     = ref_fasta,
                ref_fasta_fai = ref_fasta_fai,
                prefix        = prefix,
                min_qual      = min_qual,
                min_gq        = min_gq,
                min_dp        = min_dp,
                max_missing   = max_missing,
                min_ac        = min_ac,
                sample_list   = sample_list
        }
    }

    output {
        Array[File] filtered_vcfs        = t_01_FilterChromosome.filtered_vcf
        Array[File] filtered_vcf_indices = t_01_FilterChromosome.filtered_vcf_index
    }
}
