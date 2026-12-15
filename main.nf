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
    bwa mem -t 3 ${reference} ${read1} ${read2} | \
        samtools sort -@ 1 -o ${sample_id}.sorted.bam

    samtools index -@ 3 ${sample_id}.sorted.bam
    """
}


process BCFTOOLS {
    conda "${projectDir}/envs/bcftools.yml"

    cpus 4

    input:
    sample: AlignedSample
    reference: Path

    output:
    called: CalledSample = record(
        sample_id: sample.sample_id,
        vcf: file("${sample.sample_id}.vcf.gz"),
        index: file("${sample.sample_id}.vcf.gz.csi")
    )

    script:
    """
    bcftools mpileup -Ou -f ${reference} ${sample.bam} | \
        bcftools call -mv --ploidy 1 -Oz -o ${sample.sample_id}.vcf.gz

    bcftools index ${sample.sample_id}.vcf.gz
    """
}

process BCFTOOLS_MERGE {
    conda "${projectDir}/envs/bcftools.yml"
    
    cpus 20

    input:
        calls: Bag<CalledSample>

    output:
        filtered: MergedVcf = record(
            vcf: file("filtered.vcf.gz"),
            index: file("filtered.vcf.gz.csi")
    )
    
    script:
    def vcfs = calls.collect { c -> c.vcf.name }.join(' ')
    """bcftools merge --threads {task.cpus} -m none -Oz ${vcfs} |\
       bcftools view -v snps \
                     -m2 \
                     -M2 \
                     -Oz \
                     -o filtered.vcf.gz
       bcftools index filtered.vcf.gz
    """
}

process VCF_TO_PFILE {
    conda "${projectDir}/envs/plink2-gwas.yml"
    
    cpus 20
    
    input:
        MergedVcf
    output:
        file( "pdir" )

    
    script:
    """mkdir -p pdir
    plink2 --vcf ${MergedVcf.vcf} \
              --set-missing-var-ids '@:#:\\\$r\\\$a' \
              --make-pgen \
              --out pdir/cohort
    """
}

process LD_PRUNING {
    conda "${projectDir}/envs/plink2-gwas.yml"
    
    cpus 20
    
    input:
        pdir: Path
        window: Integer
        max_cor: Float
        
    output:
        file( "LD_out" )
    
    script:
    """plink2 --pfile ${pdir}/cohort \
              --indep-pairphase ${window} ${max_cor}\
              --out LD_out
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

    bcftools_results = BCFTOOLS(
        bwa_results,
        reference
    )
    
    bcftools_merge = BCFTOOLS_MERGE(bcftools_results.collect())
    
    pfiles = VCF_TO_PFILE(bcftools_merge)
    LD_pruning = LD_PRUNING(pfiles, params.window, params.max_cor)

    publish:
    fastp = fastp_results
    bam = bwa_results
    vcf = bcftools_results
    vcf_merge = bcftools_merge
    ld_pruning = LD_pruning
}


output {
    fastp {
        path 'fastp'
    }

    bam {
        path 'bam'
    }

    vcf {
        path 'vcf'
    }
    vcf_merge {
        path 'vcf_merge'
    }
    ld_pruning {
        path 'ld_pruning'
    }
}
