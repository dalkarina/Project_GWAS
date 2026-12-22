/*
 * This pipeline performs a genome-wide association study (GWAS) in Saccharomyces cerevisiae.
 * It covers paired-end read quality control, read alignment, joint variant calling,
 * genotype and linkage-disequilibrium filtering, principal component analysis,
 * phenotype association testing, and GWAS visualization.
 */

// Enable typed Nextflow syntax and typed records.
nextflow.enable.types = true


// Store sample metadata and the paths of a paired-end read set.
record SampleReads {
    sample_id: String
    read1: Path
    read2: Path
}

// Store quality-filtered reads and the fastp output reports.
record CleanReads {
    sample_id: String
    read1: Path
    read2: Path
    html: Path
    json: Path
}

// Store the sorted BAM file and its index for one sample.
record AlignedSample {
    sample_id: String
    bam: Path
    bai: Path
}

// Store a called VCF and its index for one sample.
record CalledSample {
    sample_id: String
    vcf: Path
    index: Path
}

// Store the final joint-called VCF and its compressed index.
record MergedVcf {
    vcf: Path
    index: Path
}


// Perform adapter trimming, quality filtering and read-length filtering.
process FASTP {
    conda "${projectDir}/envs/fastp.yml"

    input:
    // Receive metadata and paths for one paired-end sample.
    sample: SampleReads

    output:
    // Publish cleaned reads and fastp HTML/JSON reports under a typed record.
    cleaned: CleanReads = record(
        sample_id: sample.sample_id,
        read1: file("${sample.sample_id}_R1.clean.fastq.gz"),
        read2: file("${sample.sample_id}_R2.clean.fastq.gz"),
        html: file("${sample.sample_id}.html"),
        json: file("${sample.sample_id}.json")
    )

    script:
    """
    fastp \
        --in1 ${sample.read1} \
        --in2 ${sample.read2} \
        --out1 ${sample.sample_id}_R1.clean.fastq.gz \
        --out2 ${sample.sample_id}_R2.clean.fastq.gz \
        --html ${sample.sample_id}.html \
        --json ${sample.sample_id}.json \
        --thread ${task.cpus}
    """
}


// Align cleaned reads and create a coordinate-sorted, indexed BAM file.
process BWA {
    conda "${projectDir}/envs/bwa.yml"

    cpus 4

    input:
    // Receive cleaned paired-end reads and sample metadata.
    record(
        sample_id: String,
        read1: Path,
        read2: Path
    )
    // Receive the reference genome FASTA.
    reference: Path
    // Receive the auxiliary BWA index files.
    bwa_index: List<Path>

    output:
    // Publish the sorted BAM and its BAI index.
    aligned: AlignedSample = record(
        sample_id: sample_id,
        bam: file("${sample_id}.sorted.bam"),
        bai: file("${sample_id}.sorted.bam.bai")
    )

    script:
    """
    bwa mem -t 3 -R '@RG\\tID:${sample_id}\\tSM:${sample_id}' ${reference} ${read1} ${read2} | \
        samtools sort -@ 1 -o ${sample_id}.sorted.bam

    samtools index -@ 3 ${sample_id}.sorted.bam
    """
}

// Joint variant calling across all BAM files at once.
// This ensures that every sample has a genotype at each position, including 0/0 = reference,
// rather than only reporting samples that contain a variant. Diploid ploidy is used by default.
// Chromosomes are processed in parallel with xargs -P and then concatenated in .fai order.

process BCFTOOLS_JOINT {
    conda "${projectDir}/envs/bcftools.yml"

    cpus 4

    input:
    // Receive all aligned BAM records for joint variant calling.
    samples: Bag<AlignedSample>
    // Receive the reference genome FASTA.
    reference: Path

    output:
    // Publish the final concatenated VCF and its CSI index.
    filtered: MergedVcf = record(
        vcf: file("filtered.vcf.gz"),
        index: file("filtered.vcf.gz.csi")
    )

    script:
    def bams = samples.collect { s -> s.bam.name }.sort().join(' ')
    """
    samtools faidx ${reference}
    printf '%s\\n' ${bams} > bams.txt
    cut -f1 ${reference}.fai > chroms.txt

    xargs -P ${task.cpus} -I CHR sh -c '
        bcftools mpileup -Ou -a AD,DP -q 20 -Q 20 -r CHR -f ${reference} -b bams.txt |
        bcftools call -m -v -Ou |
        bcftools view -v snps -m2 -M2 -Oz -o CHR.vcf.gz
    ' < chroms.txt

    bcftools concat -Oz -o filtered.vcf.gz \$(sed 's/\$/.vcf.gz/' chroms.txt)
    bcftools index filtered.vcf.gz
    """
}


// Convert the joint-called VCF to PLINK2 pgen format and apply basic quality filters.
process VCF_TO_PFILE {
    conda "${projectDir}/envs/plink2.yml"
    
    cpus 4
    
    input:
        MergedVcf
        // Set the minimum minor allele frequency.
        maf: Float
        // Set the maximum permitted proportion of missing genotypes.
        geno: Float
    output:
        file( "pdir" )

    
    script:
    """mkdir -p pdir
    plink2 --vcf ${MergedVcf.vcf} \
              --allow-extra-chr \
              --set-all-var-ids '@:#:\$r:\$a' \
              --maf ${maf} \
              --geno ${geno} \
              --make-pgen \
              --out pdir/cohort
    """
}


// Identify variants in linkage disequilibrium for population structure analysis.
process LD_PRUNING {
    conda "${projectDir}/envs/plink2.yml"
    
    cpus 4
    
    input:
        pdir: Path
        // Set the size of the sliding variant window.
        window: Integer
        // Set the maximum permitted pairwise correlation.
        max_cor: Float
        
    output:
        file( "LD_out" )
    
    script:
    """mkdir -p LD_out
    plink2 --pfile ${pdir}/cohort \
              --allow-extra-chr \
              --indep-pairwise ${window} 1 ${max_cor} \
              --out LD_out/cohort
    """
}


// Extract the LD-independent variants into a separate PLINK2 dataset.
process EXTRACT_SNP {
    conda "${projectDir}/envs/plink2.yml"

    cpus 4

    input:
        pdir: Path
        LD_out: Path

    output:
        file( "LD_passed" )

    script:
    """mkdir -p LD_passed
    plink2 \
            --pfile ${pdir}/cohort \
            --make-pgen \
            --allow-extra-chr \
            --extract ${LD_out}/cohort.prune.in  \
            --out LD_passed/cohort
    """
}


// Calculate principal components to model population structure.
process PCA {
    conda "${projectDir}/envs/plink2.yml"

    cpus 4

    input:
        pdir: Path

    output:
        file( "PCA" )

    script:
    """mkdir -p PCA
    plink2 \
        --pfile ${pdir}/cohort \
        --pca biallelic-var-wts \
        --allow-extra-chr \
        --out PCA/cohort
    """
}


// Test all quality-filtered variants for association with the phenotype.
process GWAS {
    conda "${projectDir}/envs/plink2.yml"

    cpus 4

    input:
        pdir: Path
        pca_out: Path
        pheno: Path

    output:
        file( "GWAS" )

    script:
    """mkdir -p GWAS
    plink2 \
        --pfile ${pdir}/cohort \
        --allow-extra-chr \
        --glm hide-covar \
        --covar ${pca_out}/cohort.eigenvec \
        --covar-name PC1-PC4 \
        --covar-variance-standardize \
        --pheno ${pheno} \
        --adjust \
        --out GWAS/gwas
    """
}


// Create GWAS plots and summary files from the PLINK2 association output.
process PLOT_GWAS {
    conda "${projectDir}/envs/r-gwas.yml"

    cpus 1

    input:
        GWAS_out: Path

    output:
        file("plots")

    script:
    """
    mkdir -p plots

    Rscript ${projectDir}/scripts/plot_gwas.R \
        ${GWAS_out} \
        plots
    """
}


workflow {

    main:

    // Discover paired FASTQ files and construct a typed record for each sample.
    samples = channel.fromPath("${params.fastq_dir}/sample_*_R1.fastq.gz")
        .map { read1 ->
            def sample_id = read1.name.replace("_R1.fastq.gz", "")
            def read2 = file("${params.fastq_dir}/${sample_id}_R2.fastq.gz")

            record(
                sample_id: sample_id,
                read1: read1,
                read2: read2
            )
        }

    // Load the reference genome as a value channel.
    reference = channel.value(file(params.reference))

    // Load all auxiliary BWA reference index files as a value channel.
    bwa_index = channel.value([
        file("${params.reference}.amb"),
        file("${params.reference}.ann"),
        file("${params.reference}.bwt"),
        file("${params.reference}.pac"),
        file("${params.reference}.sa")
    ])

    // Run read-quality control independently for each sample.
    fastp_results = FASTP(samples)

    // Align cleaned reads and collect the resulting BAM channels.
    bwa_results = BWA(
        fastp_results,
        reference,
        bwa_index
    )

    // Joint-call variants across every BAM, after collecting all aligned samples.
    bcftools_merge = BCFTOOLS_JOINT(
        bwa_results.collect(),
        reference
    )
    
    // Convert the filtered VCF to PLINK2 format and apply MAF/genotype filters.
    pfiles = VCF_TO_PFILE(bcftools_merge, params.maf, params.geno)
    // Identify approximately independent variants with a pairwise LD pruning step.
    ld_pruning = LD_PRUNING(pfiles, params.window, params.max_cor)
    // Extract the variants retained after LD pruning.
    LD_passed = EXTRACT_SNP(pfiles, ld_pruning)
    // Calculate principal components from the LD-pruned dataset.
    pca_out = PCA(LD_passed)

    // Load the phenotype file as a value channel.
    pheno = channel.value(file(params.pheno))
    // Run GWAS using the phenotype and the first four principal components.
    gwas_out = GWAS(pfiles, pca_out, pheno)
    // Generate diagnostic plots and top-hit tables from the GWAS output.
    plots = PLOT_GWAS(gwas_out)


    publish:
    // Register all named workflow outputs for publication.
    fastp = fastp_results
    bam = bwa_results
    vcf_merge = bcftools_merge
    ld_pruning = ld_pruning
    ld_passed = LD_passed
    pca_out = pca_out
    gwas_out = gwas_out
    plots = plots
}


// Publish each named workflow output to the configured output directories.
output {
    fastp {
        path 'fastp'
    }

    bam {
        path 'bam'
    }

    vcf_merge {
        path 'vcf_merge'
    }
    ld_pruning {
        path 'ld_pruning'
    }
    ld_passed {
        path 'ld_passed'
    }
    pca_out {
        path 'pca_out'
    }
    gwas_out {
        path 'gwas_out'
    }
    plots {
        path 'plots'
    }
}
