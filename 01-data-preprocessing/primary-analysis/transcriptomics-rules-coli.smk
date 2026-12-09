#!/usr/bin/env python

rule fastq_qc:
    input:
        raw_fq = ancient(seq_dir + '/{dataset}/{accession}/{accession}.fastq.gz')
    output:
        qc_fq = seq_dir + '/{dataset}/{accession}/{accession}.clean.fq.gz',
        marker = touch(seq_dir + '/{dataset}/{accession}/{accession}-qc.done')
    params:
        adapters = sra_dir + '/resources/adapters.fa',
        phix = sra_dir + '/resources/phix174_ill.ref.fa.gz',
        prefix = seq_dir + '/{dataset}/{accession}/{accession}'
    threads:
        4
    resources:
        load = 4,
        mem = 1000,
        scratch = 500,
        time = lambda wildcards, attempt: attempt * 1400
    log:
        command = seq_dir + '/{dataset}/{accession}/{accession}-qc.command',
        log = seq_dir + '/{dataset}/{accession}/{accession}-qc.log',
        qerr = seq_dir + '/{dataset}/{accession}/{accession}-qc.qerr',
        qout = seq_dir + '/{dataset}/{accession}/{accession}-qc.qout'
    shell:
        '''
        command="
        bbduk.sh -Xmx1G usejni=t overwrite=t in={input.raw_fq} out=stdout.fastq outm={params.prefix}.adapter_matched.fq.gz ref={params.adapters} \
            interleaved=false ktrim=r k=23 mink=11 hdist=1 refstats={params.prefix}.adapter_trim.stats statscolumns=5 2>> {params.prefix}-qc_processing.log | \
        bbduk.sh -Xmx1G usejni=t overwrite=t in=stdin.fq out=stdout.fq outm={params.prefix}.phix_matched.fq.gz ref={params.phix} \
            interleaved=false k=31 hdist=1 refstats={params.prefix}.phix.stats statscolumns=5 2>> {params.prefix}-qc_processing.log | \
        bbduk.sh -Xmx1G usejni=t overwrite=t in=stdin.fq out={params.prefix}.clean.fq.gz outm={params.prefix}.qc_failed.fq.gz minlength=45 \
            interleaved=false qtrim=rl maq=20 maxns=1 trimq=14 stats={params.prefix}.qc.stats statscolumns=5 2>> {params.prefix}-qc_processing.log;"
        echo "$command" > {log.command}
        eval "$command" &> {log.log}
        '''


rule align:
    input:
        qc_fq = seq_dir + '/{dataset}/{accession}/{accession}.clean.fq.gz',
        marker = seq_dir + '/{dataset}/{accession}/{accession}-qc.done',
        database = '/data/seq/genomes/E.coli-strains/data/{database}/{database}.fasta'
    output:
        bam = '{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}.filter.sorted.bam',
        marker = touch('{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}-alignment.done')
    resources:
        load = 16,
        mem = 1000,
        scratch = 500,
        time = lambda wildcards, attempt: attempt * 1400
    conda:
        "sushicounter"
    log:
        command = '{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}-alignment.command',
        log = '{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}-alignment.log',
        qerr = '{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}-alignment.qerr',
        qout = '{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}-alignment.qout'
    threads:
        16
    shell:
        '''
        command="
        bwa mem -t {threads} -a {input.database} {input.qc_fq} 2> {log.log} | samtools view -h -F 4 - | sushicounter filter -i 0.97 -a 45 -c 0.8 - - 2>> {log.log} | samtools view -bh - | samtools sort -O bam -@ 4 -m 4G - > {output.bam}
        ";
        echo "$command" > {log.command};
        eval "$command"
        '''


rule featurecount:
    input:
        bam = '{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}.filter.sorted.bam',
        gff = '/data/seq/genomes/E.coli-strains/data/{database}/{database}.gff',
        marker = '{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}-alignment.done'
    output:
        fcnt = '{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}.featurecounts.out',
        marker = touch('{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}-featurecounts.done')
    params:
        features = "CDS,rRNA,tRNA,tmRNA,misc_RNA,ncRNA,CRISPR,crispr-repeat,crispr-spacer,oriC,oriT,regulatory_region",
        annotation = "GFF",
        attribute = "ID" # Note: used to be locus_tag
    resources:
        load = 16,
        mem = 1000,
        scratch = 500,
        time = lambda wildcards, attempt: attempt * 1400
    log:
        command = '{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}-featurecounts.command',
        log = '{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}-featurecounts.log',
        qerr = '{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}-featurecounts.qerr',
        qout = '{proj_dir}/{project}/{dataset}/alignments/{accession}/{accession}-vs-{database}-featurecounts.qout'
    threads:
        16
    shell:
        '''
        command="
        featureCounts -a {input.gff} -o {output.fcnt} -t {params.features} -F {params.annotation} -g {params.attribute} -T {threads} -O --primary --fraction --verbose {input.bam} &> {log.log}
        ";
        echo "$command" > {log.command};
        eval "$command"
        '''


def collect_featurecounts_summaries(wildcards):
    res = []
    for database, samples in DB_DICT.items():
        for sample in samples: 
            res.append(f'{wildcards.proj_dir}/{wildcards.project}/{wildcards.dataset}/alignments/{sample}/{sample}-vs-{database}.featurecounts.out')
    return res


rule merge: # FIXME currently gets you combined summaries for each strain
    input:
        collect_featurecounts_summaries
    output:
        summary = '{proj_dir}/{project}/{dataset}/{database}-feature-counts-summary.tsv.gz',
        marker = touch('{proj_dir}/{project}/{dataset}/{database}-feature-counts-summary.done')
    conda:
        "R"
    resources:
        load = 100,
        mem = 10000,
        scratch = 500,
        time = lambda wildcards, attempt: attempt * 1400
    log:
        command = '{proj_dir}/{project}/{dataset}/{database}-feature-counts-summary.command',
        log = '{proj_dir}/{project}/{dataset}/{database}-feature-counts-summary.log',
        qerr = '{proj_dir}/{project}/{dataset}/{database}-feature-counts-summary.qerr',
        qout = '{proj_dir}/{project}/{dataset}/{database}-feature-counts-summary.qout'
    threads:
        16
    shell:
        '''
        command="
        Rscript scripts/combine-featurecounts.R {output.summary} {input} &> {log.log}
        ";
        echo "$command" > {log.command};
        eval "$command"
        '''
