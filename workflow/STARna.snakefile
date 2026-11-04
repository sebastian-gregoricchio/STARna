#######################################
## STARna: Snakefile for RNA mapping ##
#######################################

import os
#conda_prefix = str(os.environ["CONDA_PREFIX"])

import sys
#sys.path.insert(1, conda_prefix+"/lib/python"+str(sys.version_info[0])+"."+str(sys.version_info[1])+"/site-packages")

from typing import List
import pathlib
import re
import numpy
import pandas as pd
import math
from itertools import combinations


# Define general variables
genome_fasta = str(config["genome_fasta"])


### working directory
home_dir = os.path.join(config["output_directory"],"")
shell('mkdir -p {home_dir}')
workdir: home_dir



### Other variables
if (eval(str(config["paired_end"])) == True):
    paired = True
else:
    paired = False


### Counts normalization
STRANDEDNESS = ["unstranded", "strand.forward", "strand.reverse"]
NORMALIZATIONS = (["TPM"] if eval(str(config.get("compute_TPM", True))) else []) + \
                 (["FPKM"] if eval(str(config.get("compute_FPKM", False))) else [])



# get the unique samples names and other variables
if not (os.path.exists(config["fastq_directory"])):
    os.system("printf '\033[1;31m\\n!!! *fastq_directory* does not exist !!!\\n\\n\033[0m'")

FILENAMES = next(os.walk(config["fastq_directory"]))[2]
RUNNAMES = [re.sub(rf"{config['fastq_suffix']}$", "", i) for i in FILENAMES]
SAMPLENAMES = numpy.sort(numpy.unique([re.sub(rf"{config['read_suffix'][0]}|{config['read_suffix'][1]}.*$", "", i) for i in RUNNAMES]))


### Generation of global wildcard_constraints
# Function to handle the values for the wilcards
def constraint_to(values: List[str]) -> str:
    """
    From a list, return a regular expression allowing each
    value and not other.
    ex: ["a", "b", "v"] -> (a|b|v)
    """
    if isinstance(values, str):
            raise ValueError("constraint_to(): Expected a list, got str instead")
    return "({})".format("|".join(values))

wildcard_constraints:
    SAMPLE = constraint_to(SAMPLENAMES),
    RUNS = constraint_to(RUNNAMES)


# ruleorder: fastQC_filtered_BAM > normalized_bigWig > raw_bigWig

# ========================================================================================
# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
# ========================================================================================
# Function to run all funtions
rule AAA_initialization:
    input:
        multiqc_bam_report = os.path.join("03_quality_controls/multiQC_bam.html"),
        merged_counts_unstranded = os.path.join("04_gene_counts/unstranded_merged_gene_counts.txt"),
        merged_counts_plus = os.path.join("04_gene_counts/strand.forward_merged_gene_counts.txt"),
        merged_counts_minus = os.path.join("04_gene_counts/strand.reverse_merged_gene_counts.txt"),
        normalized_counts = expand(os.path.join("04_gene_counts/{strandedness}_merged_gene_{normalization}.txt"), strandedness = STRANDEDNESS, normalization = NORMALIZATIONS)
    shell:
        """
        printf '\033[1;36mPipeline ended!\\n\033[0m'
        """

# ========================================================================================
# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
# ========================================================================================

# Generate STAR index if required [OPTIONAL]  ---------------------------------------------
if not os.path.exists(os.path.join(config["genome_directory"], "transcriptInfo.tab")):
    rule generate_genome_index:
        input:
            genome = ancient(genome_fasta),
            gtf = ancient(config["gtf"])
        output:
            transcriptInfo = os.path.join(config["genome_directory"], "transcriptInfo.tab"),
            geneInfo = os.path.join(config["genome_directory"], "geneInfo.tab"),
            exonGeTrInfo = os.path.join(config["genome_directory"], "exonGeTrInfo.tab"),
            exonInfo = os.path.join(config["genome_directory"], "exonInfo.tab")
        params:
            genome_dir = config["genome_directory"],
            overhang = config["sjdbOverhang"],
            extra_param = config["extra_param_index"]
        threads:
            workflow.cores
        log:
            out = "genome_index_log.txt"
        shell:
            """
            printf '\033[1;36mGenerating the genome index...\\n\033[0m'
            ${{CONDA_PREFIX}}/bin/STAR \
            --runThreadN {threads} \
            --runMode genomeGenerate \
            --genomeDir {params.genome_dir} \
            --genomeFastaFiles {input.genome} \
            --sjdbGTFfile {input.gtf} \
            --sjdbOverhang {params.overhang} {params.extra_param} &> {log.out}

            printf '\033[1;36mGenome index done.\\n\033[0m'
            """



# cutdapat -------------------------------------------------------------------------------
if paired:
    rule cutadapt_PE:
        input:
            R1 = os.path.join(config["fastq_directory"], "".join(["{SAMPLE}", config['read_suffix'][0], config['fastq_suffix']])),
            R2 = os.path.join(config["fastq_directory"], "".join(["{SAMPLE}", config['read_suffix'][1], config['fastq_suffix']]))
        output:
            R1_trimm = os.path.join("01_trimmed_fastq", "".join(["{SAMPLE}", config['read_suffix'][0], "_trimmed.fastq.gz"])),
            R2_trimm = os.path.join("01_trimmed_fastq", "".join(["{SAMPLE}", config['read_suffix'][1], "_trimmed.fastq.gz"]))
        params:
            sample = "{SAMPLE}",
            opts = str(config["cutadapt_trimm_options"]),
            fw_adapter_sequence = str(config["fw_adapter_sequence"]),
            rv_adapter_sequence = str(config["fw_adapter_sequence"])
        log:
            out = "01_trimmed_fastq/logs/cutadapt.{SAMPLE}.out",
            err = "01_trimmed_fastq/logs/cutadapt.{SAMPLE}.err"
        threads:
            workflow.cores
        priority: 50
        shell:
            """
            printf '\033[1;36m{params.sample}: reads trimming...\\n\033[0m'
            mkdir -p 01_trimmed_fastq/logs/

            ${{CONDA_PREFIX}}/bin/cutadapt \
            -j {threads} -e 0.1 -q 16 -O 3 --trim-n --minimum-length 25 \
            -a {params.fw_adapter_sequence} -A {params.rv_adapter_sequence} {params.opts} \
            -o {output.R1_trimm} -p {output.R2_trimm} {input.R1} {input.R2} > {log.out} 2> {log.err}
            """
else:
    rule cutadapt_SE:
        input:
            R1 = os.path.join(config["fastq_directory"], "".join(["{SAMPLE}", config['read_suffix'][0], config['fastq_suffix']]))
        output:
            R1_trimm = os.path.join("01_trimmed_fastq", "".join(["{SAMPLE}", config['read_suffix'][0], "_trimmed.fastq.gz"]))
        params:
            sample = "{SAMPLE}",
            opts = str(config["cutadapt_trimm_options"]),
            fw_adapter_sequence = str(config["fw_adapter_sequence"]),
            rv_adapter_sequence = str(config["fw_adapter_sequence"])
        log:
            out = "01_trimmed_fastq/logs/cutadapt.{SAMPLE}.out",
            err = "01_trimmed_fastq/logs/cutadapt.{SAMPLE}.err"
        priority: 50
        threads:
            workflow.cores
        shell:
            """
            printf '\033[1;36m{params.sample}: reads trimming...\\n\033[0m'
            mkdir -p 01_trimmed_fastq/logs

            $CONDA_PREFIX/bin/cutadapt \
            -j {threads} -e 0.1 -q 16 -O 3 --trim-n --minimum-length 25 \
            -a {params.fw_adapter_sequence} {params.opts} \
            -o {output.R1_trimm} {input.R1} > {log.out} 2> {log.err}
            """



# STAR mapping -----------------------------------------------------------------------------
if (paired == True):
    rule STAR_PE:
        input:
            R1_trimm = os.path.join("01_trimmed_fastq", "".join(["{SAMPLE}", config['read_suffix'][0], "_trimmed.fastq.gz"])),
            R2_trimm = os.path.join("01_trimmed_fastq", "".join(["{SAMPLE}", config['read_suffix'][1], "_trimmed.fastq.gz"])),
            transcriptInfo = ancient(os.path.join(config["genome_directory"], "transcriptInfo.tab"))
        output:
            mapping_results = expand(os.path.join("02_mapping/{SAMPLE}_{ext}"), ext = ["ReadsPerGene.out.tab", "SJ.out.tab"], allow_missing=True),
            bam = os.path.join("02_mapping/{SAMPLE}_Aligned.sortedByCoord.out.bam"),
            bai = os.path.join("02_mapping/{SAMPLE}_Aligned.sortedByCoord.out.bai"),
            #temp_folder = temp(directory("02_mapping/{SAMPLE}__STARtmp")),
            flagstat = os.path.join("02_mapping/flagstat/{SAMPLE}_flagstat.txt")
        params:
            genome_dir = config["genome_directory"],
            sample = "{SAMPLE}",
            output_prefix = "02_mapping/{SAMPLE}_",
            readFilesCommand = config["readFilesCommand"],
            star_extra_options = config["star_extra_options"]
        threads:
            max(math.floor(workflow.cores/int(config["n_parallel_samples"])), 1)
        log:
            log_final = os.path.join("02_mapping/{SAMPLE}_Log.final.out"),
            log_out = os.path.join("02_mapping/{SAMPLE}_Log.out"),
            log_progress = os.path.join("02_mapping/{SAMPLE}_Log.progress.out")
        shell:
            """
            printf '\033[1;36m{params.sample}: STAR mapping and gene counts...\\n\033[0m'

            $CONDA_PREFIX/bin/STAR \
            --runThreadN {threads} \
            --genomeDir {params.genome_dir} \
            --readFilesIn {input.R1_trimm} {input.R2_trimm} \
            --readFilesCommand {params.readFilesCommand} \
            --outFileNamePrefix {params.output_prefix} \
            --outSAMtype BAM SortedByCoordinate \
            --quantMode GeneCounts {params.star_extra_options}

            printf '\033[1;36m{params.sample}: Indexing bam...\\n\033[0m'
            $CONDA_PREFIX/bin/samtools index -@ {threads} -b {output.bam} {output.bai}

            printf '\033[1;36m{params.sample}: Computing flagstat...\\n\033[0m'
            $CONDA_PREFIX/bin/samtools flagstat {output.bam} > {output.flagstat}
            """

else:
    rule STAR_SE:
        input:
            R1_trimm = os.path.join("01_trimmed_fastq", "".join(["{SAMPLE}", config['read_suffix'][0], "_trimmed.fastq.gz"])),
            transcriptInfo = ancient(os.path.join(config["genome_directory"], "transcriptInfo.tab"))
        output:
            mapping_results = expand(os.path.join("02_mapping/{SAMPLE}_{ext}"), ext = ["ReadsPerGene.out.tab", "SJ.out.tab"], allow_missing=True),
            bam = os.path.join("02_mapping/{SAMPLE}_Aligned.sortedByCoord.out.bam"),
            bai = os.path.join("02_mapping/{SAMPLE}_Aligned.sortedByCoord.out.bai"),
            #temp_folder = temp(directory("02_mapping/{SAMPLE}__STARtmp")),
            flagstat = os.path.join("02_mapping/flagstat/{SAMPLE}_flagstat.txt")
        params:
            genome_dir = config["genome_directory"],
            sample = "{SAMPLE}",
            output_prefix = "02_mapping/{SAMPLE}_",
            readFilesCommand = config["readFilesCommand"],
            star_extra_options = config["star_extra_options"]
        threads:
            max(math.floor(workflow.cores/int(config["n_parallel_samples"])), 1)
        log:
            log_final = os.path.join("02_mapping/{SAMPLE}_Log.final.out"),
            log_out = os.path.join("02_mapping/{SAMPLE}_Log.out"),
            log_progress = os.path.join("02_mapping/{SAMPLE}_Log.progress.out")
        shell:
            """
            printf '\033[1;36m{params.sample}: STAR mapping and gene counts...\\n\033[0m'

            $CONDA_PREFIX/bin/STAR \
            --runThreadN {threads} \
            --genomeDir {params.genome_dir} \
            --readFilesIn {input.R1_trimm} \
            --readFilesCommand {params.readFilesCommand} \
            --outFileNamePrefix {params.output_prefix} \
            --outSAMtype BAM SortedByCoordinate \
            --quantMode GeneCounts {params.star_extra_options}

            printf '\033[1;36m{params.sample}: Indexing bam...\\n\033[0m'
            $CONDA_PREFIX/bin/samtools index -@ {threads} -b {output.bam} {output.bai}

            printf '\033[1;36m{params.sample}: Computing flagstat...\\n\033[0m'
            $CONDA_PREFIX/bin/samtools flagstat {output.bam} > {output.flagstat}
            """




# fastqc on bams -----------------------------------------------------------------------------
rule fastQC_bams:
    input:
        bam = os.path.join("02_mapping/{SAMPLE}_Aligned.sortedByCoord.out.bam")
    output:
        fastqc_html = os.path.join("03_quality_controls/fastqc/{SAMPLE}_Aligned.sortedByCoord.out_fastqc.html"),
        fastqc_zip = os.path.join("03_quality_controls/fastqc/{SAMPLE}_Aligned.sortedByCoord.out_fastqc.zip")
    params:
        sample = "{SAMPLE}"
    threads:
        max(math.floor(workflow.cores/len(SAMPLENAMES)), 1)
    shell:
        """
        printf '\033[1;36m{params.sample}: fastQC on bam...\\n\033[0m'
        $CONDA_PREFIX/bin/fastqc -t {threads} --outdir 03_quality_controls/fastqc {input.bam}
        """


rule multiQC_bam:
    input:
        flagstat = expand(os.path.join("02_mapping/flagstat/{sample}_flagstat.txt"), sample = SAMPLENAMES),
        fastqc = expand(os.path.join("03_quality_controls/fastqc/{sample}_Aligned.sortedByCoord.out_fastqc.zip"), sample = SAMPLENAMES)
    output:
        multiqc_bam_report = os.path.join("03_quality_controls/multiQC_bam.html")
    params:
        out_directory = "03_quality_controls",
        multiqc_bam_report_name = "multiQC_bam.html"
    log:
        out = "03_quality_controls/log/multiQC_bam_filtered.out",
        err = "03_quality_controls/log/multiQC_bam_filtered.err"
    threads: 1
    shell:
        """
        printf '\033[1;36mPerforming multiQC on BAMs/flagstat/STAR metrics...\\n\033[0m'

        mkdir -p {params.out_directory}

        $CONDA_PREFIX/bin/multiqc -f \
        -o {params.out_directory} \
        -n {params.multiqc_bam_report_name} \
        --dirs 02_mapping 02_mapping/flagstat 03_quality_controls/fastqc > {log.err} 2> {log.out}
        """



# gene annotation (symbol/biotype) from the STAR index --------------------------------------------
rule gene_annotation_from_index:
    input:
        geneInfo = ancient(os.path.join(config["genome_directory"], "geneInfo.tab")),
        exonGeTrInfo = ancient(os.path.join(config["genome_directory"], "exonGeTrInfo.tab")),
        transcriptInfo = ancient(os.path.join(config["genome_directory"], "transcriptInfo.tab")),
        exonInfo = ancient(os.path.join(config["genome_directory"], "exonInfo.tab"))
    output:
        gene_annotation = os.path.join("04_gene_counts/gene_annotation.txt")
    threads: 1
    priority: 100
    run:
        shell("printf '\033[1;36mReading gene annotation from the STAR index...\\n\033[0m'")

        import pandas as pd

        # First line of geneInfo.tab is the number of genes, then: geneID <tab> geneName <tab> geneBiotype
        with open(str(input.geneInfo)) as handle:
            n_declared = int(handle.readline().strip().split("\t")[0])

        annotation = pd.read_csv(str(input.geneInfo), sep="\t", skiprows=1, header=None,
                                 dtype=str, na_filter=False)

        if annotation.shape[1] < 2:
            # geneInfo.tab written by STAR < 2.7.1a contains only the geneID column
            annotation.columns = ["geneID"]
            annotation["geneSymbol"] = annotation["geneID"]
            annotation["geneBiotype"] = ""
            os.system("printf '\033[1;33m\\n!!! geneInfo.tab has no gene name column (STAR index older than v2.7.1a): geneSymbol will duplicate geneID. Re-generate the index to get real symbols. !!!\\n\\n\033[0m'")
        else:
            annotation = annotation.iloc[:, :3]
            annotation.columns = ["geneID", "geneSymbol", "geneBiotype"][:annotation.shape[1]]
            if "geneBiotype" not in annotation.columns:
                annotation["geneBiotype"] = ""

        # STAR falls back to the geneID when gene_name is absent from the GTF; normalize empty values too
        annotation.loc[annotation["geneSymbol"].isin(["", "-"]), "geneSymbol"] = annotation["geneID"]

        if n_declared != annotation.shape[0]:
            raise ValueError("geneInfo.tab declares %d genes but %d rows were read: the STAR index looks truncated." % (n_declared, annotation.shape[0]))

        # ---- gene lengths ----------------------------------------------------------------
        # Gene index in exonGeTrInfo.tab / transcriptInfo.tab is the row order of geneInfo.tab
        import numpy as np

        # 1) union-exon length: collapse the exons of each gene and sum the merged blocks.
        #    exonGeTrInfo.tab holds one row per exon-transcript pair, so isoforms overlap heavily.
        exons = pd.read_csv(str(input.exonGeTrInfo), sep="\t", skiprows=1, header=None,
                            usecols=[0, 1, 3], names=["start", "end", "gene_index"],
                            dtype=np.int64)
        exons = exons.sort_values(["gene_index", "start"], kind="mergesort").reset_index(drop=True)

        running_max_end = exons.groupby("gene_index", sort=False)["end"].cummax()
        first_of_gene = ~exons["gene_index"].duplicated()
        # a new block starts when this exon does not overlap anything merged so far
        new_block = first_of_gene | (exons["start"] > running_max_end.shift(1))
        exons["block"] = new_block.cumsum()

        blocks = exons.groupby("block", sort=False).agg(gene_index=("gene_index", "first"),
                                                        start=("start", "min"),
                                                        end=("end", "max"))
        blocks["length"] = blocks["end"] - blocks["start"] + 1
        union_length = blocks.groupby("gene_index")["length"].sum()

        # 2) per-transcript lengths, to summarize them per gene
        transcripts = pd.read_csv(str(input.transcriptInfo), sep="\t", skiprows=1, header=None,
                                  usecols=[5, 6, 7], names=["n_exons", "exon_index", "gene_index"],
                                  dtype=np.int64)
        tr_exons = pd.read_csv(str(input.exonInfo), sep="\t", skiprows=1, header=None,
                               usecols=[0, 1], names=["start", "end"], dtype=np.int64)

        exon_lengths = (tr_exons["end"] - tr_exons["start"] + 1).to_numpy()
        prefix = np.concatenate(([0], np.cumsum(exon_lengths)))
        start_idx = transcripts["exon_index"].to_numpy()
        transcripts["length"] = prefix[start_idx + transcripts["n_exons"].to_numpy()] - prefix[start_idx]

        per_gene = transcripts.groupby("gene_index")["length"].agg(["median", "mean", "size"])

        annotation["geneLength"] = annotation.index.map(union_length).astype("Int64")
        annotation["medianTranscriptLength"] = annotation.index.map(per_gene["median"]).round().astype("Int64")
        annotation["meanTranscriptLength"] = annotation.index.map(per_gene["mean"]).round().astype("Int64")
        annotation["nTranscripts"] = annotation.index.map(per_gene["size"]).astype("Int64")

        if annotation["geneLength"].isna().any():
            raise ValueError("%d genes got no exon in exonGeTrInfo.tab: the STAR index looks inconsistent." % int(annotation["geneLength"].isna().sum()))

        os.makedirs(os.path.dirname(str(output.gene_annotation)), exist_ok=True)
        annotation.to_csv(str(output.gene_annotation), sep="\t", index=False)


# merging gene counts -----------------------------------------------------------------------------
rule merge_counts:
    input:
        count_table = expand(os.path.join("02_mapping/{sample}_ReadsPerGene.out.tab"), sample = SAMPLENAMES),
        gene_annotation = os.path.join("04_gene_counts/gene_annotation.txt")
    output:
        merged_counts_unstranded = os.path.join("04_gene_counts/unstranded_merged_gene_counts.txt"),
        merged_counts_plus = os.path.join("04_gene_counts/strand.forward_merged_gene_counts.txt"),
        merged_counts_minus = os.path.join("04_gene_counts/strand.reverse_merged_gene_counts.txt")
    params:
        colnames = ['geneID'] + list(SAMPLENAMES),
        add_gene_symbol = eval(str(config.get("add_gene_symbol", True))),
        add_gene_biotype = eval(str(config.get("add_gene_biotype", True))),
        add_gene_length = eval(str(config.get("add_gene_length", True))),
        gene_length_mode = str(config.get("gene_length_mode", "union_exons"))
    threads:
        workflow.cores
    priority: 100
    run:
        shell("printf '\033[1;36mMerging gene counts...\\n\033[0m'")

        import pandas as pd

        # Dictionary to hold dataframes
        dfs = {}

        # Read all files
        for i, f in enumerate(list(input.count_table), start=1):
            df = pd.read_csv(f, sep="\t", skiprows=4, header=None, dtype={0: str})  # skip header rows, no headers
            df.columns = ["geneID", "unstranded", "forward", "reverse"]           # assign headers
            dfs[f"df{i}"] = df

        # Merge function
        def merge_on_col(dfs, colname):
            merged = None
            for name, df in dfs.items():
                sub = df[["geneID", colname]].copy()
                sub = sub.rename(columns={colname: f"{colname}_{name}"})  # avoid duplicate names
                if merged is None:
                    merged = sub
                else:
                    merged = pd.merge(merged, sub, on="geneID", how="outer")
            return merged

        # Gene annotation read from the STAR index (geneID / geneSymbol / geneBiotype)
        annotation = pd.read_csv(str(input.gene_annotation), sep="\t", dtype=str, na_filter=False)

        length_column = {"union_exons": "geneLength",
                         "median_transcript": "medianTranscriptLength",
                         "mean_transcript": "meanTranscriptLength"}
        if params.gene_length_mode not in length_column:
            raise ValueError("gene_length_mode must be one of %s, got '%s'." % (sorted(length_column), params.gene_length_mode))

        annotation_columns = (['geneSymbol'] if params.add_gene_symbol else []) + \
                             (['geneBiotype'] if params.add_gene_biotype else []) + \
                             ([length_column[params.gene_length_mode]] if params.add_gene_length else [])

        def add_annotation(df):
            if not annotation_columns:
                return df
            count_columns = [c for c in df.columns if c != "geneID"]
            out = pd.merge(df, annotation[["geneID"] + annotation_columns], on="geneID", how="left")
            for c in annotation_columns:
                if out[c].dtype == object:
                    out[c] = out[c].fillna("")
            if "geneSymbol" in annotation_columns:
                # genes absent from the annotation (should not happen with a matching index)
                missing = out["geneSymbol"] == ""
                out.loc[missing, "geneSymbol"] = out.loc[missing, "geneID"]
            return out[["geneID"] + annotation_columns + count_columns]

        # Create the 3 merged tables
        merged_1_2 = merge_on_col(dfs, "unstranded")
        merged_1_2.columns = params.colnames
        merged_1_2 = add_annotation(merged_1_2)

        merged_1_3 = merge_on_col(dfs, "forward")
        merged_1_3.columns = params.colnames
        merged_1_3 = add_annotation(merged_1_3)

        merged_1_4 = merge_on_col(dfs, "reverse")
        merged_1_4.columns = params.colnames
        merged_1_4 = add_annotation(merged_1_4)

        # Save results if needed
        merged_1_2.to_csv(str(output.merged_counts_unstranded), sep="\t", index=False)
        merged_1_3.to_csv(str(output.merged_counts_plus), sep="\t", index=False)
        merged_1_4.to_csv(str(output.merged_counts_minus), sep="\t", index=False)



# normalization of the gene counts (TPM/FPKM) ------------------------------------------------------
if NORMALIZATIONS:
    rule normalize_counts:
        input:
            merged_counts = expand(os.path.join("04_gene_counts/{strandedness}_merged_gene_counts.txt"), strandedness = STRANDEDNESS),
            gene_annotation = os.path.join("04_gene_counts/gene_annotation.txt")
        output:
            normalized_counts = expand(os.path.join("04_gene_counts/{strandedness}_merged_gene_{normalization}.txt"), strandedness = STRANDEDNESS, normalization = NORMALIZATIONS)
        params:
            samples = list(SAMPLENAMES),
            strandedness = STRANDEDNESS,
            normalizations = NORMALIZATIONS,
            gene_length_mode = str(config.get("gene_length_mode", "union_exons"))
        threads: 1
        priority: 100
        run:
            shell("printf '\033[1;36mNormalizing gene counts (%s)...\\n\033[0m'" % "/".join(NORMALIZATIONS))

            import pandas as pd

            length_column = {"union_exons": "geneLength",
                             "median_transcript": "medianTranscriptLength",
                             "mean_transcript": "meanTranscriptLength"}[params.gene_length_mode]

            annotation = pd.read_csv(str(input.gene_annotation), sep="\t", dtype={"geneID": str})
            kilobases = annotation.set_index("geneID")[length_column].astype(float) / 1000

            if (kilobases <= 0).any():
                raise ValueError("%d genes have a null %s: they cannot be normalized by length." % (int((kilobases <= 0).sum()), length_column))

            for strandedness, counts_file in zip(params.strandedness, list(input.merged_counts)):
                table = pd.read_csv(counts_file, sep="\t", dtype={"geneID": str})
                annotation_columns = [c for c in table.columns if c not in params.samples]
                counts = table[params.samples].astype(float)
                counts.index = table["geneID"]

                # align the lengths on the genes of this table, in its own row order
                length_kb = kilobases.reindex(counts.index)
                if length_kb.isna().any():
                    raise ValueError("%d genes of %s are missing from the gene annotation." % (int(length_kb.isna().sum()), os.path.basename(counts_file)))

                library_size = counts.sum(axis=0)
                empty_samples = list(library_size.index[library_size == 0])
                if empty_samples:
                    os.system("printf '\033[1;33m\\n!!! No counted read for: %s. Their normalized values are set to 0. !!!\\n\\n\033[0m'" % ", ".join(empty_samples))

                reads_per_kilobase = counts.div(length_kb, axis=0)

                normalized = {}
                # TPM: length first, so that each column sums to exactly 1e6
                normalized["TPM"] = reads_per_kilobase.div(reads_per_kilobase.sum(axis=0) / 1e6, axis=1)
                # FPKM: library size first
                normalized["FPKM"] = counts.div(library_size / 1e6, axis=1).div(length_kb, axis=0)

                for normalization in params.normalizations:
                    out = normalized[normalization].fillna(0.0).reset_index(drop=True)
                    out = pd.concat([table[annotation_columns], out], axis=1)
                    out.to_csv(os.path.join("04_gene_counts", "%s_merged_gene_%s.txt" % (strandedness, normalization)),
                               sep="\t", index=False, float_format="%.6f")


# ------------------------------------------------------------------------------
#                                 END pipeline
# ------------------------------------------------------------------------------
