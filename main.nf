nextflow.enable.types = true


record SampleReads {
    sample_id: String
    read1: Path
    read2: Path
}

record CleanReads {
    sample_id: String
    read1: Path
    read2: Path
    html: Path
    json: Path
}

record AlignedSample {
    sample_id: String
    bam: Path
    bai: Path
}

record CalledSample {
    sample_id: String
    vcf: Path
    index: Path
}

record MergedVcf {
    vcf: Path
    index: Path
}


process FASTP {
    conda "${projectDir}/envs/fastp.yml"

    input:
    sample: SampleReads

    output:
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


process BWA {
    conda "${projectDir}/envs/bwa.yml"

    cpus 4

    input:
    record(
        sample_id: String,
        read1: Path,
        read2: Path
    )
    reference: Path
    bwa_index: List<Path>

    output:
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

// Wspólne wywołanie wariantów na wszystkich BAM-ach naraz (joint calling).
// Dzięki temu w każdej pozycji każda próbka ma genotyp (także 0/0 = referencja),
// a nie tylko te próbki, które mają wariant. Domyślnie ploidia 2 (diploidy).
// Chromosomy liczone równolegle (xargs -P), potem sklejane w kolejności z .fai.
process BCFTOOLS_JOINT {
    conda "${projectDir}/envs/bcftools.yml"

    cpus 4

    input:
    samples: Bag<AlignedSample>
    reference: Path

    output:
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

process VCF_TO_PFILE {
    conda "${projectDir}/envs/plink2.yml"
    
    cpus 4
    
    input:
        MergedVcf
        maf: Float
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

process LD_PRUNING {
    conda "${projectDir}/envs/plink2.yml"
    
    cpus 4
    
    input:
        pdir: Path
        window: Integer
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

process GWAS {
    conda "${projectDir}/envs/plink2.yml"

    cpus 4

    input:
        ld_passed: Path
        pca_out: Path
        pheno: Path
        pfilter: Float

    output:
        file( "GWAS" )

    script:
    """mkdir -p GWAS
    plink2 \
        --pfile ${ld_passed}/cohort \
        --allow-extra-chr \
        --glm hide-covar \
        --covar ${pca_out}/cohort.eigenvec \
        --covar-name PC1-PC4 \
        --covar-variance-standardize \
        --pheno ${pheno} \
        --adjust \
        --pfilter ${pfilter}\
        --out GWAS/gwas
    """
}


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

    reference = channel.value(file(params.reference))

    bwa_index = channel.value([
        file("${params.reference}.amb"),
        file("${params.reference}.ann"),
        file("${params.reference}.bwt"),
        file("${params.reference}.pac"),
        file("${params.reference}.sa")
    ])

    fastp_results = FASTP(samples)

    bwa_results = BWA(
        fastp_results,
        reference,
        bwa_index
    )

    bcftools_merge = BCFTOOLS_JOINT(
        bwa_results.collect(),
        reference
    )
    
    pfiles = VCF_TO_PFILE(bcftools_merge, params.maf, params.geno)
    ld_pruning = LD_PRUNING(pfiles, params.window, params.max_cor)
    LD_passed = EXTRACT_SNP(pfiles, ld_pruning)
    pca_out = PCA(LD_passed)

    pheno = channel.value(file(params.pheno))
    gwas_out = GWAS(pfiles, pca_out, pheno, params.pfilter)
    plots = PLOT_GWAS(gwas_out)


    publish:
    fastp = fastp_results
    bam = bwa_results
    vcf_merge = bcftools_merge
    ld_pruning = ld_pruning
    ld_passed = LD_passed
    pca_out = pca_out
    gwas_out = gwas_out
    plots = plots
}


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
